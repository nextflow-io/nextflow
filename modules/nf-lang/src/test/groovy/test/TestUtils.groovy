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

package test

import java.nio.file.Files
import java.nio.file.Path

/**
 * Helpers for the Spock specs.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class TestUtils {

    /**
     * Create a file (and its parent directories).
     *
     * @param parent
     * @param name
     * @param contents
     */
    static Path tempFile(Path parent, String name, String contents = null) {
        final result = parent.resolve(name)
        Files.createDirectories(result.getParent())
        Files.createFile(result)
        if( contents )
            result.text = contents
        return result
    }

}
