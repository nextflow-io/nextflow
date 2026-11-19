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
package nextflow.config.spec;

import java.util.List;
import java.util.Map;

import nextflow.script.types.Duration;
import nextflow.script.types.MemoryUnit;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class SpecNodeTest {

    @Test
    void inferProcessConfigOptionsFromDirectives() {
        var scope = (SpecNode.Scope) SpecNode.ROOT.children().get("process");

        // every directive should have a description, even if it is overloaded
        for( var name : List.of("arch", "cache", "clusterOptions", "cpus", "disk", "publishDir") )
            assertThat(option(scope, name).description()).as(name).isNotEmpty();

        assertThat(option(scope, "clusterOptions").types()).containsExactlyInAnyOrder(String.class, List.class, String[].class);
        assertThat(option(scope, "cpus").types()).containsExactly(Integer.class);
        assertThat(option(scope, "errorStrategy").types()).containsExactly(String.class);
        assertThat(option(scope, "executor").types()).containsExactly(String.class);
        assertThat(option(scope, "ext").types()).containsExactly(Map.class);
        assertThat(option(scope, "memory").types()).containsExactly(MemoryUnit.class);
        assertThat(option(scope, "publishDir").types()).containsExactlyInAnyOrder(Map.class, String.class, List.class);
        assertThat(option(scope, "resourceLimits").types()).containsExactly(Map.class);
        assertThat(option(scope, "secret").types()).containsExactly(List.class);
        assertThat(option(scope, "time").types()).containsExactly(Duration.class);
    }

    @Test
    void defineRetryPolicyConfigOptions() {
        assertThat(retryPolicy("delay").types()).containsExactly(Duration.class);
        assertThat(retryPolicy("maxDelay").types()).containsExactly(Duration.class);
        assertThat(retryPolicy("maxAttempts").types()).containsExactly(Integer.class);
        assertThat(retryPolicy("jitter").types()).containsExactly(Double.class);
        assertThat(retryPolicy("multiplier").types()).containsExactly(Double.class);
        assertThat(retryPolicy("delay").description()).isNotEmpty();
    }

    private static SpecNode.Option option(SpecNode.Scope scope, String name) {
        return (SpecNode.Option) scope.children().get(name);
    }

    private static SpecNode.Option retryPolicy(String name) {
        return SpecNode.ROOT.getOption(List.of("nextflow", "retryPolicy", name));
    }

}
