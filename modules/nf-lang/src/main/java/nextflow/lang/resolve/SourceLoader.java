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

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

/**
 * Reads the source files of a program. Tests and editors replace the
 * file system with their own sources.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public interface SourceLoader {

    /**
     * The text of a file, or null if it does not exist.
     *
     * @param path an absolute, normalized path
     */
    String read(Path path) throws IOException;

    /**
     * Whether a file or directory exists.
     *
     * @param path an absolute, normalized path
     */
    default boolean exists(Path path) {
        return Files.exists(path);
    }
}
