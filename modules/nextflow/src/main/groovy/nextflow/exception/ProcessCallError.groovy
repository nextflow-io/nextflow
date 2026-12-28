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

package nextflow.exception

import groovy.transform.CompileStatic
import groovy.transform.InheritConstructors

/**
 * Raised when a process called in an operator closure has no result, for
 * example because the task failed and its error was ignored.
 *
 * It stops the closure and is not reported to the user, because the task failure
 * is handled by the task error strategy. It is an {@link Error} so that it is not
 * caught by a `catch( Exception e )` in the closure.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@CompileStatic
@InheritConstructors
class ProcessCallError extends Error {
}
