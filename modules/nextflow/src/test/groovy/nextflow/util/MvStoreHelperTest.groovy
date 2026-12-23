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

package nextflow.util

import java.nio.file.Files
import java.nio.file.Path

import org.h2.mvstore.DataUtils
import org.h2.mvstore.MVStore
import org.h2.mvstore.MVStoreException
import spock.lang.Specification
import spock.lang.TempDir

class MvStoreHelperTest extends Specification {

    @TempDir
    Path folder

    def 'should survive interrupted reads and writes' () {
        given:
        def file = folder.resolve('data.mv')
        def store = MvStoreHelper.builder(file).cacheSize(0).open()
        def map = store.<Integer,byte[]>openMap('entries')
        and:
        for( int i=0; i<2_000; i++ ) map.put(i, new byte[1024])
        store.commit()

        when:
        Thread.currentThread().interrupt()
        for( int i=0; i<2_000; i++ ) map.get(i)
        map.put(2_000, new byte[1024])
        and: 'commit clears the flag'
        def interrupted = Thread.currentThread().isInterrupted()
        store.commit()
        Thread.interrupted()
        then:
        interrupted
        (0..2_000).every { map.get(it).length == 1024 }

        when:
        store.close()
        store = MvStoreHelper.builder(file).open()
        map = store.openMap('entries')
        then:
        (0..2_000).every { map.get(it).length == 1024 }

        cleanup:
        Thread.interrupted()
        store?.closeImmediately()
    }

    def 'should write a standard mvstore file' () {
        given:
        def file = folder.resolve('data.mv')
        def store = MvStoreHelper.builder(file).open()
        store.openMap('entries').put('foo', 'bar')
        store.close()

        when:
        def plain = new MVStore.Builder().fileName(file.toString()).open()
        then:
        Files.exists(file)
        plain.openMap('entries').get('foo') == 'bar'

        cleanup:
        plain?.close()
    }

    def 'should lock the file' () {
        given:
        def file = folder.resolve('data.mv')
        def store = MvStoreHelper.builder(file).open()

        when:
        MvStoreHelper.builder(file).open()
        then:
        def e = thrown(MVStoreException)
        e.errorCode == DataUtils.ERROR_FILE_LOCKED

        cleanup:
        store?.close()
    }
}
