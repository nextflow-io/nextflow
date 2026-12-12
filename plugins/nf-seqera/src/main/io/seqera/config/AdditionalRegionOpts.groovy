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
import groovy.transform.EqualsAndHashCode
import groovy.transform.ToString
import groovy.transform.TupleConstructor

/**
 * An entry of the {@code seqera.executor.additionalRegions} setting: a region the scheduler
 * can use besides the primary one, optionally with the network to run tasks in.
 *
 * An entry is either a region name (e.g. {@code 'us-east-1'}) or a map such as
 * {@code [region: 'us-east-1', network: [vpcId: 'vpc-1', subnetIds: ['subnet-1'], securityGroups: ['sg-1']]]}.
 */
@ToString(includeNames = true, ignoreNulls = true)
@EqualsAndHashCode
@TupleConstructor
@CompileStatic
class AdditionalRegionOpts {

    static final String SETTING = 'seqera.executor.backend.additionalRegions'

    private static final Set<String> REGION_KEYS = Set.of('region', 'network')

    private static final Set<String> NETWORK_KEYS = Set.of('vpcId', 'subnetIds', 'securityGroups')

    final String region

    /** The VPC ID, or {@code null} when not specified */
    final String vpcId

    /** The subnet IDs, or {@code null} when not specified */
    final List<String> subnetIds

    /** The security group IDs, or {@code null} when not specified */
    final List<String> securityGroups

    /**
     * Whether a network was specified for this region.
     */
    boolean hasNetwork() {
        return vpcId || subnetIds || securityGroups
    }

    /**
     * Parse the {@code additionalRegions} setting.
     *
     * @param value a list whose entries are region names or maps, a single map, or a comma-separated string of region names
     * @return the parsed regions; an empty list only for a literal empty list, which overrides the compute
     *      environment's regions, else {@code null} when no region is named (the setting is absent, or only
     *      blank or null entries, e.g. an unset param), so the compute environment's regions apply
     */
    static List<AdditionalRegionOpts> parse(Object value) {
        if( value == null )
            return null
        if( value instanceof Collection && value.isEmpty() )
            return List.of()
        final result = new ArrayList<AdditionalRegionOpts>()
        final seen = new HashSet<String>()
        for( Object entry : entries(value) ) {
            final opts = parseEntry(entry)
            if( !opts )
                continue
            // the scheduler rejects a region named twice, comparing them lowercased
            if( !seen.add(opts.region.toLowerCase()) )
                throw new IllegalArgumentException("Duplicate region '${opts.region}' in '${SETTING}'")
            result.add(opts)
        }
        return result ?: null
    }

    private static Collection entries(Object value) {
        if( value instanceof Map )
            return List.of(value)
        if( value instanceof Collection )
            return value as Collection
        if( value instanceof CharSequence )
            return value.toString().tokenize(',')
        throw new IllegalArgumentException("Invalid '${SETTING}' value: ${value} - expected a list or a comma-separated string")
    }

    private static AdditionalRegionOpts parseEntry(Object entry) {
        // a null entry is skipped, rather than turned into a region named 'null'
        if( entry == null )
            return null
        if( entry instanceof Map )
            return fromMap(entry as Map)
        final region = entry.toString().trim()
        return region ? new AdditionalRegionOpts(region) : null
    }

    private static AdditionalRegionOpts fromMap(Map map) {
        checkKeys(map, REGION_KEYS, SETTING)
        final region = map.region?.toString()?.trim()
        if( !region )
            throw new IllegalArgumentException("Missing 'region' in '${SETTING}' entry: ${map}")
        final network = map.network
        if( network == null )
            return new AdditionalRegionOpts(region)
        if( network !instanceof Map )
            throw new IllegalArgumentException("Invalid 'network' in '${SETTING}' entry for region '${region}' - expected a map, got: ${network}")
        final net = network as Map
        checkKeys(net, NETWORK_KEYS, "${SETTING}.network")
        return new AdditionalRegionOpts(
            region,
            net.vpcId?.toString()?.trim() ?: null,
            stringList(net, 'subnetIds', region),
            stringList(net, 'securityGroups', region) )
    }

    private static void checkKeys(Map map, Set<String> allowed, String setting) {
        for( Object key : map.keySet() ) {
            if( key?.toString() !in allowed )
                throw new IllegalArgumentException("Unknown option '${key}' in '${setting}' - valid options: ${allowed.toSorted().join(', ')}")
        }
    }

    private static List<String> stringList(Map network, String name, String region) {
        final value = network.get(name)
        if( value == null )
            return null
        if( value !instanceof Collection )
            throw new IllegalArgumentException("Invalid '${name}' in '${SETTING}.network' for region '${region}' - expected a list, got: ${value}")
        final result = (value as Collection).collect { it?.toString()?.trim() }.findAll { it } as List<String>
        return result ?: null
    }
}
