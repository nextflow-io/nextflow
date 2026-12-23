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

package io.seqera.wave.plugin

import groovy.transform.CompileStatic
import io.seqera.wave.api.ContainerConfig
import io.seqera.wave.api.ContainerLayer
import nextflow.util.CacheHelper

/**
 * Nextflow-specific operations on the Wave API container config
 */
@CompileStatic
class ContainerConfigHelper {

    static void prependLayer(ContainerConfig config, ContainerLayer layer) {
        if( config.layers==null )
            config.layers = new ArrayList<>(10)
        config.layers.add(0, layer)
    }

    /**
     * Merge two configs; values in {@code right} take priority.
     */
    static ContainerConfig merge(ContainerConfig left, ContainerConfig right) {
        new ContainerConfig(
                right.entrypoint ?: left.entrypoint,
                right.cmd ?: left.cmd,
                mergeEnv(left.env, right.env),
                right.workingDir ?: left.workingDir,
                mergeLayers(left.layers, right.layers) )
    }

    protected static List<String> mergeEnv(List<String> left, List<String> right) {
        if( left==null && right==null )
            return null
        final result = new ArrayList<String>(10)
        if( left )
            result.addAll(left)
        if( !right )
            return result
        for(String it : right) {
            final pair = it.tokenize('=')
            // a var in the right list replaces the same var in the left list
            final p = result.findIndexOf { it.startsWith(pair[0]+'=')}
            if( p!=-1 ) {
                result.remove(p)
                result.add(p, it)
            }
            else
                result.add(it)
        }
        return result
    }

    protected static List<ContainerLayer> mergeLayers(List<ContainerLayer> left, List<ContainerLayer> right) {
        if( left==null && right==null )
            return null
        final result = new ArrayList<ContainerLayer>()
        if( left ) result.addAll(left)
        if( right ) result.addAll(right)
        return result
    }

    // the result is part of the task hash: changing the inputs breaks resume
    static String fingerprint(ContainerConfig config) {
        final allMeta = new ArrayList()
        allMeta.add( config.entrypoint ?: 'no-entry' )
        allMeta.add( config.cmd ?: 'no-cmd' )
        allMeta.add( config.env ?: 'no-env' )
        allMeta.add( config.workingDir ?: 'no-workdir')
        final layers0 = config.layers ?: Collections.<ContainerLayer>emptyList()
        for( ContainerLayer it : layers0 ) {
            if( !it.skipHashing )
                allMeta.add(fingerprint(it))
        }
        return CacheHelper.hasher(allMeta).hash().toString()
    }

    static String fingerprint(ContainerLayer layer) {
        final allMeta = new ArrayList()
        allMeta.add( layer.location ?: 'no-location' )
        allMeta.add( layer.gzipDigest ?: 'no-gzipDigest' )
        allMeta.add( layer.gzipSize ?: 0 )
        allMeta.add( layer.tarDigest ?: 'no-tarDigest')
        return CacheHelper.hasher(allMeta).hash().toString()
    }
}
