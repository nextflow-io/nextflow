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

package nextflow.scm

import java.nio.file.Path
import java.util.concurrent.ConcurrentHashMap

import groovy.transform.CompileStatic
import io.seqera.npr.client.RegistryClient
import nextflow.module.RegistryClientFactory
import nextflow.module.RegistryPipelineRepository
import nextflow.util.TestOnly
import org.eclipse.jgit.api.Git
import org.eclipse.jgit.lib.Constants
import org.eclipse.jgit.revwalk.RevWalk
import org.eclipse.jgit.transport.Transport
import org.eclipse.jgit.treewalk.TreeWalk

/** Serves registry pipelines to the run cache from a local repo with one tag per release */
@CompileStatic
class RegistryRepositoryProvider extends RepositoryProvider {

    static final String PLATFORM = 'registry'

    static final String PUBLIC_HOST = 'registry.nextflow.io'

    private static final Map<String,RegistryClient> clients = new ConcurrentHashMap<>()

    // page URL of each registered host, so the configured scheme and path are kept
    private static final Map<String,String> servers = new ConcurrentHashMap<>()

    // sync once per process: one run reads files many times
    private static final Set<String> synced = ConcurrentHashMap.newKeySet()

    // keep a strong reference: JGit holds transports only by weak reference
    private static final RegistryTransport TRANSPORT = new RegistryTransport()

    static {
        Transport.register(TRANSPORT)
    }

    /** Make a registry host usable as a hub, with the client to sync from it and its page URL */
    static void register(String host, RegistryClient client, String server) {
        // hosts are case-insensitive: the cached remote may differ from the config
        clients.put(host.toLowerCase(), client)
        servers.put(host.toLowerCase(), server)
    }

    /** Sync again on the next access, as a new process would */
    @TestOnly
    static void forget() {
        synced.clear()
        clients.clear()
        servers.clear()
    }

    /** Provider config of a registry host, so that it works as a hub */
    static ProviderConfig config(String host) {
        return new ProviderConfig(host, [platform: PLATFORM, server: servers.get(host.toLowerCase()) ?: "https://${host}".toString()])
    }

    static Collection<String> hosts() {
        return clients.keySet()
    }

    static RegistryClient client(String host) {
        // host not registered or configured: use the default API path without credentials
        return clients.get(host.toLowerCase()) ?: RegistryClientFactory.forUrls(["https://${host}/api".toString()], null)
    }

    /** Local repo with the fetched releases, next to the run-cache clone so `drop` removes both */
    static Path repository(String project) {
        return AssetManager.root.toPath().resolve(MultiRevisionRepository.REPOS_SUBDIR).resolve(project).resolve('registry.git')
    }

    /** Sync the latest release, and the given version if any */
    static Path sync(String host, String project, String version = null) {
        final repo = repository(project)
        final key = version ? "${repo}@${version}".toString() : repo.toString()
        if( synced.add(key) ) {
            // a versioned sync also covers the latest
            synced.add(repo.toString())
            RegistryPipelineRepository.sync(repo, client(host), project, version)
        }
        return repo
    }

    RegistryRepositoryProvider(String project, ProviderConfig config) {
        this.project = project
        this.config = config
    }

    @Override
    String getName() { config.name }

    @Override
    String getEndpointUrl() { getCloneUrl() }

    @Override
    String getContentUrl(String path) { "${getRepositoryUrl()}/${path}" }

    @Override
    String getCloneUrl() { "${RegistryTransport.SCHEME}://${config.domain}/${project}" }

    @Override
    String getRepositoryUrl() { "${config.server}/pipelines/${project}" }

    @Override
    byte[] readBytes(String path) {
        try( final git = Git.open(sync(config.domain, project, revision).toFile()) ) {
            final db = git.repository
            final id = db.resolve((revision ?: Constants.HEAD) + '^{commit}')
            if( !id )
                return null
            try( final walk = new RevWalk(db) ) {
                final tree = TreeWalk.forPath(db, path, walk.parseCommit(id).tree)
                return tree ? db.open(tree.getObjectId(0)).bytes : null
            }
        }
    }

    @Override
    List<RepositoryEntry> listDirectory(String path, int depth) {
        final repo = sync(config.domain, project, revision)
        return new LocalRepositoryProvider(repo.fileName.toString(), new ProviderConfig('local', [path: repo.parent.toString()])).listDirectory(path, depth)
    }
}
