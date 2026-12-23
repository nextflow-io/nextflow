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

package nextflow.sort

import java.nio.file.Files
import java.nio.file.Path

import spock.lang.Specification
import spock.lang.TempDir

class MvStoreSortTest extends Specification {

    @TempDir
    Path folder

    def 'should sort the entries' () {
        given:
        def temp = folder.resolve('sort')
        def expected = (0..<1_000).collect { String.format('%04d', it) }
        def sort = new MvStoreSort<String>()
        sort.tempDir(temp)
        sort.sliceMaxItems(100)
        sort.create()

        when:
        def result = []
        expected.shuffled(new Random(1)).each { sort.add(it) }
        sort.sort { result << it }
        then:
        result == expected

        when:
        sort.close()
        then:
        !Files.exists(temp)
    }
}
