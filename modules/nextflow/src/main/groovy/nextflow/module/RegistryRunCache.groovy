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

import groovy.transform.CompileStatic
import io.seqera.npr.client.RegistryClient
import nextflow.exception.AbortOperationException
import nextflow.file.FileHelper
import nextflow.file.FileMutex
import nextflow.util.VersionNumber

/** Run cache of registry pipelines: one copy per version, never updated since a published version never changes */
@CompileStatic
class RegistryRunCache {

    static final String DIR = '.registry'

    final Path root

    RegistryRunCache(Path assets) {
        this.root = assets.resolve(DIR)
    }

    Path dir(String name, String version) {
        // the version comes from `-r` and must not escape the cache
        if( !version || version.startsWith('.') || version.contains('/') || version.contains('\\') )
            throw new AbortOperationException("Not a valid pipeline version: ${version}")
        return root.resolve(name).resolve(version)
    }

    boolean has(String name, String version) {
        return Files.isDirectory(dir(name, version))
    }

    /** Installed versions, highest first */
    List<String> versions(String name) {
        final base = root.resolve(name)
        if( !Files.isDirectory(base) )
            return []
        final result = new ArrayList<String>()
        // a dot folder is an install in progress
        base.eachDir { Path p -> if( !p.fileName.toString().startsWith('.') ) result.add(p.fileName.toString()) }
        return result.sort { String a, String b -> compare(b, a) }
    }

    /** Pipelines with at least one installed version, as {@code scope/name} */
    List<String> list() {
        if( !Files.isDirectory(root) )
            return []
        final result = new ArrayList<String>()
        root.eachDir { Path scope ->
            scope.eachDir { Path name ->
                final full = "${scope.fileName}/${name.fileName}".toString()
                if( versions(full) )
                    result.add(full)
            }
        }
        return result.sort()
    }

    /** Return the installed release, installing it first if missing */
    Path install(PipelineSource source, RegistryClient client) {
        final target = dir(source.name, source.version)
        if( Files.isDirectory(target) )
            return target
        // the lock stops a second run from replacing a copy that a first run is using
        Files.createDirectories(target.parent)
        final lock = target.resolveSibling(".${target.fileName}.lock").toFile()
        final mutex = new FileMutex(target: lock, timeout: '10min', waitMessage: "Another Nextflow instance is installing ${source.name}@${source.version} -- please wait")
        try {
            mutex.lock {
                if( !Files.isDirectory(target) )
                    ModuleStorage.installPipeline(target, source, new PipelineGitFetcher(), client, false)
            }
        }
        finally {
            lock.delete()
        }
        return target
    }

    /** Delete one version, or every version when {@code version} is null */
    boolean drop(String name, String version) {
        final target = version ? dir(name, version) : root.resolve(name)
        if( !Files.isDirectory(target) )
            return false
        FileHelper.deletePath(target)
        return true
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
