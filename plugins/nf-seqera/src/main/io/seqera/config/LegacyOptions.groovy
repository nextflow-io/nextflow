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

package io.seqera.config

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j

/**
 * The deprecated {@code seqera.executor} option names, laid out after the scheduler v1a1 API, and
 * the v1b1-style names that replace them. A deprecated name keeps working: its value is moved to
 * the new name, unless the new name is set too, in which case the new one wins.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class LegacyOptions {

    /** Deprecated {@code seqera.executor} option paths, mapped to the paths that replace them */
    static final Map<String,String> CONFIG = Collections.unmodifiableMap([
        'provider'                              : 'backend.type',
        'region'                                : 'backend.region',
        'computeEnvId'                          : 'backend.computeEnvId',
        'additionalRegions'                     : 'backend.additionalRegions',
        'providerConfig'                        : 'backend.config',
        'predictionModel'                       : 'scheduling.predictionModel',
        'fusionMode'                            : 'fusion.mode',
        'shellEnabled'                          : 'access.shell',
        'schedulingRequirement.maxCpusPerUser'  : 'scheduling.maxCpusPerUser',
        'machineRequirement.provisioning'       : 'scheduling.provisioning',
        'machineRequirement.maxSpotAttempts'    : 'scheduling.maxSpotAttempts',
        'machineRequirement.onDemandCostRatio'  : 'scheduling.onDemandCostRatio',
        'machineRequirement.machineTypes'       : 'machine.types',
        'machineRequirement.machineFamilies'    : 'machine.types',
        'machineRequirement.diskSize'           : 'machine.disk.size',
        'machineRequirement.diskAllocation'     : 'machine.disk.allocation',
        'machineRequirement.diskMountPath'      : 'machine.disk.mountPath',
    ] as LinkedHashMap<String,String>)

    /** Deprecated {@code seqera/*} process hint keys, mapped to the keys that replace them */
    static final Map<String,String> HINTS = Collections.unmodifiableMap(
        CONFIG.findAll { String k, String v -> k == 'predictionModel' || k.startsWith('machineRequirement.') }
    )

    /**
     * Rewrite the deprecated options of the {@code seqera.executor} config map with their new names.
     *
     * @param opts the {@code seqera.executor} config map
     * @return a copy of the map holding the new names only
     */
    static Map<String,Object> normalize(Map opts) {
        final result = deepCopy(opts)
        for( Map.Entry<String,String> entry : CONFIG.entrySet() ) {
            final value = remove(result, entry.key)
            if( value == null )
                continue
            log.debug "Config option 'seqera.executor.${entry.key}' is deprecated -- use 'seqera.executor.${entry.value}' instead"
            if( get(result, entry.value) == null )
                put(result, entry.value, value)
        }
        // drop the deprecated scopes left empty
        for( String scope : ['machineRequirement', 'schedulingRequirement'] ) {
            if( result.get(scope) instanceof Map && (result.get(scope) as Map).isEmpty() )
                result.remove(scope)
        }
        return result
    }

    /**
     * Get the value at a dot-separated path of a nested map.
     */
    static Object get(Map map, String path) {
        Object current = map
        for( String key : path.tokenize('.') ) {
            if( !(current instanceof Map) )
                return null
            current = (current as Map).get(key)
        }
        return current
    }

    /**
     * Set the value at a dot-separated path of a nested map, creating the intermediate maps.
     * A null value removes the entry.
     */
    static void put(Map map, String path, Object value) {
        final keys = path.tokenize('.')
        Map current = map
        for( String key : keys.subList(0, keys.size()-1) ) {
            if( !(current.get(key) instanceof Map) )
                current.put(key, new LinkedHashMap())
            current = current.get(key) as Map
        }
        if( value == null )
            current.remove(keys.last())
        else
            current.put(keys.last(), value)
    }

    private static Object remove(Map map, String path) {
        final keys = path.tokenize('.')
        final parent = keys.size() > 1 ? get(map, keys.subList(0, keys.size()-1).join('.')) : map
        return parent instanceof Map ? (parent as Map).remove(keys.last()) : null
    }

    private static Map<String,Object> deepCopy(Map map) {
        final result = new LinkedHashMap<String,Object>()
        for( Map.Entry entry : (map ?: Map.of()).entrySet() )
            result.put(entry.key as String, entry.value instanceof Map ? deepCopy(entry.value as Map) : entry.value)
        return result
    }
}
