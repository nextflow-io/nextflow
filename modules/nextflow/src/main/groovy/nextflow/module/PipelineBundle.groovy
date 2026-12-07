/*
 * Copyright 2013-2026, Seqera Labs
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

package nextflow.module

import java.nio.file.FileVisitResult
import java.nio.file.Files
import java.nio.file.LinkOption
import java.nio.file.Path
import java.nio.file.SimpleFileVisitor
import java.nio.file.attribute.BasicFileAttributes

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.exception.AbortOperationException
import org.apache.commons.compress.archivers.tar.TarArchiveEntry
import org.apache.commons.compress.archivers.tar.TarArchiveOutputStream
import org.apache.commons.compress.compressors.gzip.GzipCompressorOutputStream
import org.eclipse.jgit.ignore.IgnoreNode
import org.eclipse.jgit.dircache.DirCacheIterator
import org.eclipse.jgit.lib.FileMode
import org.eclipse.jgit.lib.Repository
import org.eclipse.jgit.lib.RepositoryBuilder
import org.eclipse.jgit.treewalk.FileTreeIterator
import org.eclipse.jgit.treewalk.TreeWalk
import org.eclipse.jgit.treewalk.filter.PathFilter

/**
 * Creates the {@code .tar.gz} bundle of a pipeline: every file except {@code .git},
 * files ignored by Git, {@code .module-info} and installed registry modules
 */
@Slf4j
@CompileStatic
class PipelineBundle {

    /** Relative paths to bundle, sorted. Symlinks are never followed */
    static List<Path> files(Path dir) {
        return new ArrayList<Path>(entries(dir).keySet())
    }

    /** Write the bundle and return its checksum as {@code sha256:<hex>} */
    static String create(Path dir, Path target) {
        try {
            Files.newOutputStream(target).withCloseable { fos ->
                new GzipCompressorOutputStream(fos).withCloseable { gzos ->
                    new TarArchiveOutputStream(gzos).withCloseable { tos ->
                        tos.setLongFileMode(TarArchiveOutputStream.LONGFILE_POSIX)
                        tos.setBigNumberMode(TarArchiveOutputStream.BIGNUMBER_POSIX)
                        for( final it : entries(dir).entrySet() ) {
                            final file = dir.resolve(it.key)
                            // fixed mtime and no owner, so the same tree always gives the same checksum
                            final entry = new TarArchiveEntry(it.key.toString())
                            entry.setSize(Files.size(file))
                            entry.setMode(it.value ? 0755 : 0644)
                            entry.setModTime(0L)
                            tos.putArchiveEntry(entry)
                            Files.copy(file, tos)
                            tos.closeArchiveEntry()
                        }
                    }
                }
            }
        }
        catch( Exception e ) {
            Files.deleteIfExists(target)
            throw new AbortOperationException("Failed to create pipeline bundle", e)
        }
        return 'sha256:' + ModuleStorage.computeBundleChecksum(target)
    }

    /** Each relative path mapped to its executable flag, sorted by path */
    private static Map<Path,Boolean> entries(Path dir) {
        final repo = openRepository(dir)
        final result = new TreeMap<Path,Boolean>()
        try {
            result.putAll(repo != null ? checkout(repo, dir) : walk(dir))
        }
        finally {
            repo?.close()
        }
        result.remove(dir.fileSystem.getPath(ModuleInfo.MODULE_INFO_FILE))
        return result
    }

    private static Repository openRepository(Path dir) {
        final gitDir = new RepositoryBuilder().findGitDir(dir.toFile()).gitDir
        if( gitDir == null )
            return null
        final repo = new RepositoryBuilder().setGitDir(gitDir).build()
        if( repo.bare ) {
            repo.close()
            return null
        }
        return repo
    }

    private static boolean isInstalledModule(Path dir) {
        return Files.exists(dir.resolve(ModuleInfo.MODULE_INFO_FILE))
    }

    /** Files of the work tree under dir that are tracked, or untracked and not ignored */
    private static Map<Path,Boolean> checkout(Repository repo, Path dir) {
        final root = repo.workTree.toPath().toRealPath()
        final real = dir.toRealPath()
        final base = root.relativize(real).toString()
        final result = new LinkedHashMap<Path,Boolean>()
        final skipped = new ArrayList<String>()
        try( final walk = new TreeWalk(repo) ) {
            walk.addTree(new FileTreeIterator(repo))
            walk.addTree(new DirCacheIterator(repo.readDirCache()))
            if( base )
                walk.setFilter(PathFilter.create(base))
            while( walk.next() ) {
                final work = walk.getTree(0, FileTreeIterator)
                final tracked = walk.getTree(1, DirCacheIterator) != null
                // Git never ignores a tracked file; files in an ignored folder have only an index entry
                if( !tracked && (work == null || work.isEntryIgnored()) )
                    continue
                final file = root.resolve(walk.pathString)
                final mode = walk.getFileMode(work != null ? 0 : 1)
                if( walk.isSubtree() ) {
                    if( !(file != real && file.startsWith(real) && isInstalledModule(file)) )
                        walk.enterSubtree()
                }
                else if( mode == FileMode.SYMLINK || mode == FileMode.GITLINK )
                    skipped.add(walk.pathString)
                else if( Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS) )
                    result.put(real.relativize(file), mode == FileMode.EXECUTABLE_FILE)
            }
        }
        if( skipped )
            log.warn "Not bundling symlinks or nested Git repositories: ${skipped.join(', ')}"
        return result
    }

    // outside a checkout only the root .gitignore applies, nested ones are not read
    private static Map<Path,Boolean> walk(Path dir) {
        final ignore = new IgnoreNode()
        final gitignore = dir.resolve('.gitignore')
        if( Files.exists(gitignore) )
            gitignore.withInputStream { is -> ignore.parse(is) }
        final result = new LinkedHashMap<Path,Boolean>()
        Files.walkFileTree(dir, new SimpleFileVisitor<Path>() {
            @Override
            FileVisitResult preVisitDirectory(Path d, BasicFileAttributes attrs) {
                if( d == dir )
                    return FileVisitResult.CONTINUE
                if( d.fileName.toString() == '.git' || isInstalledModule(d) || ignored(d, true) )
                    return FileVisitResult.SKIP_SUBTREE
                return FileVisitResult.CONTINUE
            }

            @Override
            FileVisitResult visitFile(Path file, BasicFileAttributes attrs) {
                if( attrs.isRegularFile() && !ignored(file, false) )
                    result.put(dir.relativize(file), Files.isExecutable(file))
                return FileVisitResult.CONTINUE
            }

            private boolean ignored(Path p, boolean isDir) {
                return ignore.isIgnored(dir.relativize(p).toString(), isDir) == IgnoreNode.MatchResult.IGNORED
            }
        })
        return result
    }
}
