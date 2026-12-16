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

package nextflow.secret;

import java.util.List;

import groovy.lang.GroovyObjectSupport;
import nextflow.SysEnv;
import nextflow.exception.AbortOperationException;
import nextflow.plugin.Plugins;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Implements dynamic secret providing loading strategy
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class SecretsLoader {

    private static final Logger log = LoggerFactory.getLogger(SecretsLoader.class);

    private static class Holder {
        static final SecretsLoader INSTANCE = new SecretsLoader();
    }

    private volatile SecretsProvider provider;

    private SecretsLoader() {}

    public static SecretsLoader getInstance() {
        return Holder.INSTANCE;
    }

    public static boolean isEnabled() {
        return "true".equals(SysEnv.get("NXF_ENABLE_SECRETS", "true"));
    }

    public SecretsProvider load() {
        if( provider != null )
            return provider;
        synchronized (this) {
            if( provider != null )
                return provider;
            return provider = load0();
        }
    }

    private SecretsProvider load0() {
        // discover all available secrets provider
        final List<SecretsProvider> all = Plugins.getPriorityExtensions(SecretsProvider.class);
        // find first activable in the current environment
        SecretsProvider provider = null;
        for( SecretsProvider it : all ) {
            if( it.activable() ) {
                provider = it;
                break;
            }
        }
        log.debug("Discovered secrets providers: {} - activable => {}", all, provider);
        if( provider != null )
            return provider.load();
        else
            throw new AbortOperationException("Unable to load secrets provider");
    }

    public void reset() {
        provider = null;
    }

    protected static Object makeSecretsContext(SecretsProvider provider) {
        return new SecretsContext(provider);
    }

    public static Object secretContext() {
        final SecretsProvider provider = isEnabled() ? getInstance().load() : new NullProvider();
        return makeSecretsContext(provider);
    }

    public static Object secretContext(SecretsProvider provider) {
        return makeSecretsContext(provider);
    }

    /**
     * Resolves `secrets.NAME` in config files and scripts
     */
    private static class SecretsContext extends GroovyObjectSupport {

        private final SecretsProvider provider;

        SecretsContext(SecretsProvider provider) {
            this.provider = provider;
        }

        @Override
        public Object getProperty(String name) {
            if( provider == null )
                throw new AbortOperationException("Unable to resolve secrets." + name + " - no secret provider is available");
            final Secret secret = provider.getSecret(name);
            return secret != null ? secret.getValue() : null;
        }
    }

}
