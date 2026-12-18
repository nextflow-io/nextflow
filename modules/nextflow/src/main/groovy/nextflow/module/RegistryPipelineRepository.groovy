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

import java.nio.file.Files
import java.nio.file.Path
import java.time.Instant
import java.time.ZoneOffset
import java.util.stream.Collectors

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import io.seqera.npr.api.schema.v1.PipelineReleaseStatus
import io.seqera.npr.api.schema.v1.PipelineReleaseSummary
import io.seqera.npr.client.RegistryClient
import nextflow.exception.AbortOperationException
import nextflow.file.FileHelper
import nextflow.file.FileMutex
import nextflow.util.VersionNumber
import org.eclipse.jgit.api.Git
import org.eclipse.jgit.dircache.DirCache
import org.eclipse.jgit.dircache.DirCacheEntry
import org.eclipse.jgit.lib.CommitBuilder
import org.eclipse.jgit.lib.Constants
import org.eclipse.jgit.lib.FileMode
import org.eclipse.jgit.lib.ObjectId
import org.eclipse.jgit.lib.PersonIdent
import org.eclipse.jgit.lib.Ref
import org.eclipse.jgit.lib.Repository
import org.eclipse.jgit.transport.RefSpec

/** Bare repo with one tag per registry release, so the run cache can clone it */
@Slf4j
@CompileStatic
class RegistryPipelineRepository {

    /** Branch of the latest version, used when no version is given */
    static final String BRANCH = 'latest'

    private static final String FETCH_REF = 'refs/registry/fetch'

    /** Add the latest published release and the requested one; drop tags of unpublished releases */
    static void sync(Path repo, RegistryClient client, String name, String version = null) {
        Files.createDirectories(repo.parent)
        final lock = repo.resolveSibling(".${repo.fileName}.lock").toFile()
        final mutex = new FileMutex(target: lock, timeout: '60s', waitMessage: "Another Nextflow instance is updating ${repo} -- please wait", errorMessage: "Unable to acquire exclusive lock after 60s on file: ${lock}")
        try {
            mutex.lock { sync0(repo, client, name, version) }
        }
        finally {
            lock.delete()
        }
    }

    private static void sync0(Path repo, RegistryClient client, String name, String version) {
        try( final git = open(repo) ) {
            final db = git.repository
            final published = new ArrayList<String>()
            for( PipelineReleaseSummary summary : client.listPipelineReleases(name).releases ) {
                if( summary.status == PipelineReleaseStatus.PUBLISHED )
                    published.add(summary.version)
                // a revoked release must not run, not even from the cache
                else if( db.findRef(Constants.R_TAGS + summary.version) != null )
                    git.tagDelete().setTags(summary.version).call()
            }
            // fetch only what is needed now: older versions are added when requested
            final newest = published.max { String a, String b -> compare(a, b) }
            final wanted = [newest, version].findAll { String v -> v in published }
            for( String v : wanted ) {
                if( db.findRef(Constants.R_TAGS + v) != null )
                    continue
                // skip a release that cannot be fetched (e.g. its repo was deleted) so the other one still syncs
                try {
                    final release = PipelineSource.resolve(client, name, v)
                    final commit = release.artifactChecksum ? commitBundle(git, client, release) : fetchCommit(git, release)
                    git.tag().setName(release.version).setAnnotated(false).setObjectId(db.parseCommit(commit)).call()
                }
                catch( Exception e ) {
                    log.warn "Cannot add release ${name}@${v} -- ${e.message}"
                }
            }
            final top = latest(db)
            if( top )
                git.branchCreate().setName(BRANCH).setForce(true).setStartPoint(db.parseCommit(top)).call()
        }
    }

    private static Git open(Path repo) {
        return Files.exists(repo.resolve('HEAD'))
            ? Git.open(repo.toFile())
            : Git.init().setBare(true).setInitialBranch(BRANCH).setDirectory(repo.toFile()).call()
    }

    /** Fetch a Git release by commit id, or by tag or branch if the host does not allow fetch by id */
    private static ObjectId fetchCommit(Git git, PipelineSource release) {
        final db = git.repository
        final wants = [release.commitId] + (release.revision ? [Constants.R_TAGS + release.revision, Constants.R_HEADS + release.revision] : [])
        for( String want : wants.findAll() ) {
            try {
                git.fetch().setRemote(release.repositoryUrl).setRefSpecs(new RefSpec("+${want}:${FETCH_REF}")).call()
                final id = db.resolve((release.commitId ?: FETCH_REF) + '^{commit}')
                if( id )
                    return id
            }
            catch( Exception e ) {
                log.debug "Cannot fetch ${want} of ${release.name}@${release.version} from ${release.repositoryUrl} -- ${e.message}"
            }
        }
        throw new AbortOperationException("Cannot fetch commit ${release.commitId ?: release.revision} of pipeline ${release.name}@${release.version} from ${release.repositoryUrl}")
    }

    /** Commit a bundle release with a fixed author and time, so a bundle always gives the same commit */
    private static ObjectId commitBundle(Git git, RegistryClient client, PipelineSource release) {
        final db = git.repository
        final tmp = Files.createTempDirectory(db.directory.toPath().parent, '.bundle-')
        try( final inserter = db.newObjectInserter() ) {
            ModuleStorage.extractBundle(client, release, tmp)
            // built from the files, not with `git add`, so a .gitignore in the bundle cannot exclude files
            final index = DirCache.newInCore()
            final builder = index.builder()
            final files = Files.walk(tmp).withCloseable { it.filter { Path f -> Files.isRegularFile(f) }.collect(Collectors.toList()) }
            for( Path f : files ) {
                final entry = new DirCacheEntry(tmp.relativize(f).toString().replace(File.separatorChar, '/' as char))
                entry.fileMode = Files.isExecutable(f) ? FileMode.EXECUTABLE_FILE : FileMode.REGULAR_FILE
                entry.setObjectId(Files.newInputStream(f).withCloseable { is -> inserter.insert(Constants.OBJ_BLOB, Files.size(f), is) })
                builder.add(entry)
            }
            builder.finish()
            final who = new PersonIdent('Nextflow registry', 'registry@nextflow.io', Instant.EPOCH, ZoneOffset.UTC)
            final commit = new CommitBuilder()
            commit.treeId = index.writeTree(inserter)
            commit.author = who
            commit.committer = who
            commit.message = "${release.name}@${release.version}".toString()
            final id = inserter.insert(commit)
            inserter.flush()
            return id
        }
        finally {
            FileHelper.deletePath(tmp)
        }
    }

    /** The commit of the highest version */
    private static ObjectId latest(Repository db) {
        final top = db.refDatabase.getRefsByPrefix(Constants.R_TAGS).max { Ref a, Ref b -> compare(Repository.shortenRefName(a.name), Repository.shortenRefName(b.name)) }
        return top ? (db.refDatabase.peel(top).peeledObjectId ?: top.objectId) : null
    }

    /** Semver order: a pre-release such as 2.0.0-rc1 comes before 2.0.0 */
    static int compare(String a, String b) {
        final pa = a.split('-', 2)
        final pb = b.split('-', 2)
        final core = new VersionNumber(pa[0]) <=> new VersionNumber(pb[0])
        if( core != 0 )
            return core
        if( pa.length != pb.length )
            return pa.length < pb.length ? 1 : -1
        return pa.length == 1 ? 0 : new VersionNumber(pa[1]) <=> new VersionNumber(pb[1])
    }
}
