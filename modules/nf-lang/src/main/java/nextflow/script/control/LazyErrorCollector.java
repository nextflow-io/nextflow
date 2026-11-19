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
package nextflow.script.control;

import org.codehaus.groovy.control.CompilerConfiguration;
import org.codehaus.groovy.control.ErrorCollector;

/**
 * Error collector that does not throw exceptions.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class LazyErrorCollector extends ErrorCollector {

    public LazyErrorCollector(CompilerConfiguration configuration) {
        super(configuration);
    }

    @Override
    protected void failIfErrors() {
    }

    /**
     * Remove the errors and warnings that were added after the given
     * counts, so that the collector has no errors if none are left.
     *
     * @param errorCount
     * @param warningCount
     */
    public void truncate(int errorCount, int warningCount) {
        while( errors != null && errors.size() > errorCount )
            errors.removeLast();
        if( errors != null && errors.isEmpty() )
            errors = null;
        while( warnings != null && warnings.size() > warningCount )
            warnings.removeLast();
        if( warnings != null && warnings.isEmpty() )
            warnings = null;
    }

}
