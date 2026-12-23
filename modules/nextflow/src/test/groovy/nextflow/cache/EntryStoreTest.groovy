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

package nextflow.cache

import java.nio.file.Files
import java.nio.file.Path
import java.security.MessageDigest

import ch.qos.logback.classic.Logger
import ch.qos.logback.classic.spi.ILoggingEvent
import ch.qos.logback.core.read.ListAppender
import org.slf4j.LoggerFactory
import spock.lang.Specification
import spock.lang.TempDir
import spock.lang.Unroll

class EntryStoreTest extends Specification {

    @TempDir
    Path folder

    static byte[] key(int i) {
        Arrays.copyOf(MessageDigest.getInstance('SHA-256').digest("key-$i".toString().bytes), 16)
    }

    static byte[] value(int i) { "value-$i".toString().bytes }

    static boolean hasEntries(EntryStore store, int count) {
        (0..<count).every { store.get(key(it)) == value(it) }
    }

    static MvStoreEntryStore mvStore(Path folder, boolean compact=true) {
        new MvStoreEntryStore(folder.resolve('db.mv'), compact)
    }

    static LevelDbEntryStore levelDb(Path folder) {
        new LevelDbEntryStore(folder.resolve('db'))
    }

    def 'should get, put and delete entries' () {
        given:
        def store = OPEN(folder)

        when:
        store.put(key(1), value(1))
        store.put(key(2), value(2))
        store.put(key(2), value(3))
        store.delete(key(1))
        then:
        store.get(key(1)) == null
        store.get(key(2)) == value(3)

        when:
        store.close()
        store = OPEN(folder)
        then:
        store.get(key(1)) == null
        store.get(key(2)) == value(3)

        cleanup:
        store?.close()

        where:
        OPEN << [ this.&mvStore, this.&levelDb ]
    }

    def 'should compact on close' () {
        given:
        def store = mvStore(folder)

        when:
        for( int n=0; n<10; n++ ) {
            for( int i=0; i<1_000; i++ ) store.put(key(i), Arrays.copyOf(value(i+n), 1024))
            store.store.commit()
        }
        store.close()
        then:
        Files.size(folder.resolve('db.mv')) < 2_000_000

        when:
        store = mvStore(folder)
        then:
        (0..<1_000).every { store.get(key(it)) == Arrays.copyOf(value(it+9), 1024) }

        cleanup:
        store?.close()
    }

    def 'should close on an interrupted thread' () {
        given:
        def store = mvStore(folder)
        for( int i=0; i<100; i++ ) store.put(key(i), value(i))

        when:
        Thread.currentThread().interrupt()
        store.close()
        Thread.interrupted()
        and:
        store = mvStore(folder)
        then:
        hasEntries(store, 100)

        cleanup:
        Thread.interrupted()
        store?.close()
    }

    def 'should keep every write accepted while closing' () {
        given:
        def store = mvStore(folder)
        def accepted = 0

        when: 'the writer runs until the store rejects a write'
        def writer = Thread.startDaemon {
            try {
                while( true ) { store.put(key(accepted), value(accepted)); accepted++ }
            }
            catch( Exception e ) { }
        }
        sleep 300
        store.close()
        writer.join(10_000)
        and:
        store = mvStore(folder)
        then:
        accepted > 0
        hasEntries(store, accepted)

        cleanup:
        store?.close()
    }

    @Unroll
    def 'should not hang on close when the commit fails: interrupted=#INTERRUPTED' () {
        given:
        def store = mvStore(folder)
        for( int i=0; i<100; i++ ) store.put(key(i), value(i))
        and: 'every write fails'
        store.store.fileStore.fileChannel.close()

        when:
        def flag = null
        def thread = Thread.startDaemon {
            if( INTERRUPTED ) Thread.currentThread().interrupt()
            store.close()
            flag = Thread.currentThread().isInterrupted()
        }
        thread.join(10_000)
        then:
        !thread.isAlive()
        flag == INTERRUPTED

        where:
        INTERRUPTED << [false, true]
    }

    def 'should warn once on close when a background save failed' () {
        given:
        def logger = (Logger) LoggerFactory.getLogger(MvStoreEntryStore)
        def appender = new ListAppender<ILoggingEvent>()
        appender.start()
        logger.addAppender(appender)
        and:
        def store = mvStore(folder)
        store.put(key(1), value(1))
        store.store.fileStore.fileChannel.close()

        when: 'H2 closes the store by itself'
        try { store.store.commit() } catch( Exception e ) { }
        store.close()
        store.close()
        then:
        appender.list.count { it.formattedMessage.startsWith('Unable to save cache DB') } == 1

        cleanup:
        logger.detachAppender(appender)
    }

    def 'should fail to open a truncated file' () {
        given:
        def store = mvStore(folder)
        for( int i=0; i<1_000; i++ ) store.put(key(i), value(i))
        store.close()
        and:
        def file = folder.resolve('db.mv')
        file.bytes = Arrays.copyOf(file.bytes, (int)(Files.size(file) / 2))

        when:
        mvStore(folder)
        then:
        def e = thrown(IOException)
        e.message.contains('damaged')
    }

    def 'should reopen an empty store that was not closed' () {
        given:
        mvStore(folder).store.closeImmediately()

        when:
        def store = mvStore(folder)
        then:
        store.get(key(1)) == null

        cleanup:
        store?.close()
    }

    def 'should keep the entries when compaction fails' () {
        given:
        def store = mvStore(folder)
        for( int i=0; i<100; i++ ) store.put(key(i), value(i))
        and: 'the compaction file cannot be created'
        def temp = Files.createDirectories(folder.resolve('db.mv.tempFile/x'))

        when:
        store.close()
        and:
        temp.parent.deleteDir()
        store = mvStore(folder)
        then:
        hasEntries(store, 100)

        cleanup:
        store?.close()
    }

    /*
     * The file was written by H2 2.3.232, with a map named 'entries', 2 KB pages and
     * the 100 entries given by key(i) and value(i). Do not write it again with a newer version.
     */
    def 'should read a file written by an earlier version' () {
        given:
        Files.copy(EntryStoreTest.getResourceAsStream('/nextflow/cache/entries-2.3.232.mv'), folder.resolve('db.mv'))

        when:
        def store = mvStore(folder)
        then:
        hasEntries(store, 100)

        when:
        store.put(key(100), value(100))
        store.close()
        store = mvStore(folder)
        then:
        hasEntries(store, 101)

        cleanup:
        store?.close()
    }
}
