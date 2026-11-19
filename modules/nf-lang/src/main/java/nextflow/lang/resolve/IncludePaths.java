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
package nextflow.lang.resolve;

import java.net.URI;
import java.nio.file.Files;
import java.nio.file.Path;

import nextflow.module.spi.RemoteModuleResolver;
import nextflow.module.spi.RemoteModuleResolverProvider;

/**
 * Resolve the source of an include to the included script.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class IncludePaths {

    private IncludePaths() {}

    /**
     * @return true if the given include source refers to a local module, i.e. it is a path to a
     * script. Any other include source is a remote module reference -- a malformed one is
     * reported as an invalid module reference by the resolver.
     */
    public static boolean isLocalModule(String source) {
        return source.startsWith("/") || source.startsWith("./") || source.startsWith("../");
    }

    /**
     * Resolve an include source to the URI of the included script.
     *
     * @param uri the URI of the including script
     * @param source the include source
     * @param projectDir the project directory, used to resolve remote modules
     */
    public static URI getIncludeUri(URI uri, String source, Path projectDir) {
        var localUri = getLocalIncludeUri(uri, source);
        if( localUri != null )
            return localUri;
        // Resolve a remote module relative to the including module's directory
        // (context-relative), so a workflow module's own dependencies are found under its
        // nested `modules/` directory (nested vendoring). Any other script -- the entry
        // script, or a plain local script -- resolves against the project directory.
        var base = RemoteModuleResolver.resolveBaseDir(uri, projectDir);
        return RemoteModuleResolverProvider.getInstance()
            .resolve(source, base)
            .normalize()
            .toUri();
    }

    /**
     * Resolve a local include source to the URI of the included script.
     *
     * @param uri the URI of the including script
     * @param source the include source
     * @return the include URI, or null if the source is not a local module
     */
    public static URI getLocalIncludeUri(URI uri, String source) {
        if( !isLocalModule(source) )
            return null;
        Path includePath = Path.of(uri).getParent().resolve(source);
        if( Files.isDirectory(includePath) )
            includePath = includePath.resolve("main.nf");
        else if( !source.endsWith(".nf") )
            includePath = Path.of(includePath.toString() + ".nf");
        return includePath.normalize().toUri();
    }

}
