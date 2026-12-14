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

package io.seqera.util

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import io.seqera.config.LegacyOptions
import io.seqera.config.MachineOpts
import io.seqera.config.SchedulingOpts

/**
 * Resolves the {@code seqera/*} process hints: per-task overrides of the
 * {@code seqera.executor.machine} and {@code seqera.executor.scheduling} settings.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class HintHelper {

    static final String PREFIX = 'seqera/'

    static final String PREDICTION_MODEL_KEY = 'scheduling.predictionModel'

    /** Hint keys overriding the {@code seqera.executor.machine} settings */
    static final Set<String> MACHINE_KEYS = Set.of('machine.types', 'machine.disk.size', 'machine.disk.allocation', 'machine.disk.mountPath')

    /** Hint keys overriding the {@code seqera.executor.scheduling} settings */
    static final Set<String> SCHEDULING_KEYS = Set.of('scheduling.provisioning', 'scheduling.maxSpotAttempts', 'scheduling.onDemandCostRatio', PREDICTION_MODEL_KEY)

    /**
     * Hint key turning Fusion snapshots on or off for a single process. It overrides the run-level
     * {@code fusion.snapshots} setting: there is no {@code seqera.executor} config option for it.
     */
    static final String FUSION_SNAPSHOT_KEY = 'fusion.snapshot'

    /** Hint keys overriding the run-level {@code fusion} settings */
    static final Set<String> FUSION_KEYS = Set.of(FUSION_SNAPSHOT_KEY)

    /** Every recognized hint key: the current ones and the deprecated ones, see {@link LegacyOptions#HINTS} */
    static final Set<String> KNOWN_KEYS = Collections.unmodifiableSet(
        (MACHINE_KEYS + SCHEDULING_KEYS + FUSION_KEYS + LegacyOptions.HINTS.keySet()) as Set<String>
    )

    private static final String SUPPORTED_KEYS_MSG =
        (MACHINE_KEYS + SCHEDULING_KEYS + FUSION_KEYS).collect { PREFIX + it }.sort().join(', ')

    /**
     * Extract hints consumed by the Seqera executor and validate them.
     *
     * <p>Both {@code seqera/}-prefixed and unprefixed keys that match one of the
     * {@link #KNOWN_KEYS} are returned with the prefix (if any) stripped. When the
     * same logical key appears both prefixed and unprefixed, the prefixed form
     * wins (executor-targeted hints override the general form). A deprecated key
     * (e.g. {@code machineRequirement.provisioning}) is returned under the key that
     * replaces it (e.g. {@code scheduling.provisioning}), unless that key is set too.</p>
     *
     * <p>Foreign-namespaced keys (e.g. {@code awsbatch/...}) and unprefixed keys
     * that are not recognized are ignored — they may be targeted at another
     * executor. Unrecognized {@code seqera/}-prefixed keys raise an error, since
     * they were explicitly targeted at this executor.</p>
     *
     * @param hints the full hints map from task config
     * @return a map of known hint names (no prefix) to values
     */
    static Map<String, Object> extractSeqeraHints(Map<String, Object> hints) {
        if( !hints )
            return Collections.emptyMap()

        final unprefixed = new LinkedHashMap<String, Object>()
        final prefixed = new LinkedHashMap<String, Object>()
        for( Map.Entry<String, Object> entry : hints.entrySet() ) {
            final key = entry.key
            if( !key )
                continue

            if( key.startsWith(PREFIX) ) {
                final stripped = key.substring(PREFIX.length())
                if( !KNOWN_KEYS.contains(stripped) )
                    throw new IllegalArgumentException("Unknown Seqera Platform hint: '${key}' — supported keys are: ${SUPPORTED_KEYS_MSG}")
                prefixed.put(stripped, entry.value)
            }
            else if( !key.contains('/') && KNOWN_KEYS.contains(key) ) {
                unprefixed.put(key, entry.value)
            }
        }

        unprefixed.putAll(prefixed)
        return normalize(unprefixed)
    }

    private static Map<String, Object> normalize(Map<String, Object> hints) {
        final result = new LinkedHashMap<String, Object>()
        for( Map.Entry<String, Object> entry : hints.entrySet() ) {
            final current = LegacyOptions.HINTS.get(entry.key)
            if( !current ) {
                result.put(entry.key, entry.value)
            }
            else if( !hints.containsKey(current) ) {
                log.warn1("Process hint '${PREFIX}${entry.key}' is deprecated -- use '${PREFIX}${current}' instead")
                result.put(current, entry.value)
            }
        }
        return result
    }

    /**
     * Overlay the {@code machine.*} hints onto the config-scope machine settings.
     * Hint values take precedence; a null hint value clears the setting.
     *
     * @param base the config-scope machine settings
     * @param hints the full hints map from task config
     * @return the machine settings with the hints overlaid
     */
    static MachineOpts overlayMachine(MachineOpts base, Map<String, Object> hints) {
        final overrides = extractSeqeraHints(hints).findAll { it.key in MACHINE_KEYS }
        if( !overrides )
            return base
        final Map<String, Object> merged = [
            types: base?.types,
            disk: [size: base?.disk?.size, allocation: base?.disk?.allocation, mountPath: base?.disk?.mountPath]
        ] as Map<String, Object>
        return new MachineOpts(overlay(merged, 'machine.', overrides))
    }

    /**
     * Overlay the {@code scheduling.*} hints onto the config-scope scheduling settings.
     * Hint values take precedence; a null hint value clears the setting.
     *
     * @param base the config-scope scheduling settings
     * @param hints the full hints map from task config
     * @return the scheduling settings with the hints overlaid
     */
    static SchedulingOpts overlayScheduling(SchedulingOpts base, Map<String, Object> hints) {
        final overrides = extractSeqeraHints(hints).findAll { it.key in SCHEDULING_KEYS }
        if( !overrides )
            return base
        final Map<String, Object> merged = [
            provisioning: base?.provisioning,
            maxSpotAttempts: base?.maxSpotAttempts,
            onDemandCostRatio: base?.onDemandCostRatio,
            predictionModel: base?.predictionModel,
            maxCpusPerUser: base?.maxCpusPerUser
        ] as Map<String, Object>
        return new SchedulingOpts(overlay(merged, 'scheduling.', overrides))
    }

    private static Map<String, Object> overlay(Map<String, Object> base, String prefix, Map<String, Object> overrides) {
        for( Map.Entry<String, Object> entry : overrides.entrySet() )
            LegacyOptions.put(base, entry.key.substring(prefix.length()), entry.value)
        return base
    }

    /**
     * Resolve the per-task prediction model from the {@code seqera/scheduling.predictionModel}
     * hint, or its deprecated form {@code seqera/predictionModel}.
     *
     * @param hints the full hints map from task config
     * @return the raw value (e.g. {@code "qr/v3"}, {@code "none"}) or {@code null}
     */
    static String resolvePredictionModel(Map<String, Object> hints) {
        final value = extractSeqeraHints(hints).get(PREDICTION_MODEL_KEY)
        return value != null ? value.toString() : null
    }

    /**
     * Resolve the per-task {@code seqera/fusion.snapshot} hint.
     *
     * @param hints the full hints map from task config
     * @return {@code true} or {@code false} when the hint is set, or {@code null} when it is not,
     *      in which case the task follows the run-level {@code fusion.snapshots} setting
     * @throws IllegalArgumentException when the value is not a boolean
     */
    static Boolean resolveFusionSnapshot(Map<String, Object> hints) {
        final value = extractSeqeraHints(hints).get(FUSION_SNAPSHOT_KEY)
        if( value == null )
            return null
        if( value instanceof Boolean )
            return (Boolean) value
        final str = value.toString().trim().toLowerCase()
        if( str == 'true' || str == 'false' )
            return str == 'true'
        throw new IllegalArgumentException("Invalid Seqera Platform hint '${PREFIX}${FUSION_SNAPSHOT_KEY}' value: '${value}' -- it must be either true or false")
    }

}
