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

import groovy.transform.CompileStatic
import org.eclipse.jgit.lib.Repository
import org.eclipse.jgit.transport.Transport
import org.eclipse.jgit.transport.TransportProtocol
import org.eclipse.jgit.transport.URIish

/** JGit transport for nfregistry:// URLs: syncs the local registry repo, then serves it locally */
@CompileStatic
class RegistryTransport extends TransportProtocol {

    static final String SCHEME = 'nfregistry'

    @Override
    String getName() { 'Nextflow registry' }

    @Override
    Set<String> getSchemes() { Collections.singleton(SCHEME) }

    @Override
    Set<TransportProtocol.URIishField> getRequiredFields() { EnumSet.of(TransportProtocol.URIishField.HOST, TransportProtocol.URIishField.PATH) }

    @Override
    Set<TransportProtocol.URIishField> getOptionalFields() { EnumSet.of(TransportProtocol.URIishField.PORT) }

    @Override
    Transport open(URIish uri, Repository local, String remoteName) {
        return Transport.open(local, target(uri))
    }

    @Override
    Transport open(URIish uri) {
        return Transport.open(target(uri))
    }

    // the clone's origin keeps the registry host, so later commands find the registry provider
    private static URIish target(URIish uri) {
        final host = uri.port > 0 ? "${uri.host}:${uri.port}".toString() : uri.host
        final project = uri.path.replaceFirst('^/', '').replaceFirst(/\.git$/, '')
        return new URIish(RegistryRepositoryProvider.sync(host, project).toUri().toString())
    }
}
