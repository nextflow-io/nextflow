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

import com.google.common.hash.HashCode
import nextflow.SysEnv
import nextflow.exception.AbortOperationException
import nextflow.util.CacheHelper
import spock.lang.Specification
import spock.lang.TempDir
import spock.lang.Unroll
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class DefaultCacheStoreTest extends Specification {

    def 'should get and put cache entries' () {
        given:
        def folder = Files.createTempDirectory('test')
        def uuid = UUID.randomUUID()
        def runName = 'test_1'
        and:
        def store = new DefaultCacheStore(uuid, runName, folder); store.open()

        and:
        def key1 = CacheHelper.hasher('ONE').hash()
        def key2 = CacheHelper.hasher('TWO').hash()
        def value = "Hello world"

        when:
        store.putEntry(key1, value.bytes)
        then:
        new String(store.getEntry(key1)) == value
        and:
        store.getEntry(key2) == null

        when:
        store.deleteEntry(key1)
        then:
        store.getEntry(key1) == null

        cleanup:
        store?.close()
        folder?.deleteDir()
    }

    private static final UUID SESSION = UUID.randomUUID()

    @TempDir
    Path folder

    private Path getDataDir() { folder.resolve("cache/$SESSION") }

    private DefaultCacheStore newStore(String runName='run_1') { new DefaultCacheStore(SESSION, runName, folder) }

    private static HashCode key(int i) { CacheHelper.hasher(i).hash() }

    /** Write a cache with entries 0..count-1, indexed by run_1 */
    private void createCache(boolean legacy, int count=10) {
        SysEnv.push(legacy ? [NXF_LEGACY_CACHE: 'true'] : [:])
        try {
            final store = newStore().open()
            for( int i=0; i<count; i++ ) {
                store.putEntry(key(i), "value-$i".toString().bytes)
                store.writeIndex(key(i), false)
            }
            store.close()
        }
        finally {
            SysEnv.pop()
        }
    }

    private static boolean hasEntries(DefaultCacheStore store, int count=10) {
        (0..<count).every { new String(store.getEntry(key(it))) == "value-$it" }
    }

    private boolean isMvStore() { Files.exists(dataDir.resolve('db.mv')) }

    private boolean isLevelDb() { Files.exists(dataDir.resolve('db/CURRENT')) }

    @Unroll
    def 'should choose the store: leveldb=#OLD mvstore=#NEW optout=#OPT_OUT read=#READ' () {
        given:
        if( OLD ) createCache(true)
        if( NEW ) createCache(false)
        SysEnv.push(OPT_OUT ? [NXF_LEGACY_CACHE: 'true'] : [:])

        when:
        def store = READ ? newStore().openForRead() : newStore().open()
        then:
        mvStore == HAS_MV
        levelDb == HAS_LEVEL
        !(OLD || NEW) || hasEntries(store)

        cleanup:
        store?.close()
        SysEnv.pop()

        where:
        OLD   | NEW   | OPT_OUT | READ  || HAS_MV | HAS_LEVEL
        false | true  | false   | false || true   | false
        false | true  | true    | false || true   | false
        false | true  | true    | true  || true   | false
        true  | true  | false   | false || true   | true
        true  | true  | true    | false || true   | true
        true  | true  | false   | true  || true   | true
        true  | false | false   | false || true   | true
        true  | false | false   | true  || false  | true
        true  | false | true    | false || false  | true
        true  | false | true    | true  || false  | true
        false | false | false   | false || true   | false
        false | false | true    | false || false  | true
    }

    def 'should migrate a leveldb cache' () {
        given:
        createCache(true, 1_000)
        and: 'a file left by an interrupted migration'
        dataDir.resolve('db.mv.migrating').text = 'garbage'

        when:
        def store = newStore('run_2').open()
        then:
        hasEntries(store, 1_000)
        mvStore
        levelDb
        !Files.exists(dataDir.resolve('db.mv.migrating'))

        cleanup:
        store?.close()
    }

    def 'should fail when the migration fails' () {
        given:
        createCache(true)
        and: 'the new file cannot be written'
        def blocker = Files.createDirectories(dataDir.resolve('db.mv.migrating/x'))

        when:
        newStore('run_2').open()
        then:
        def e = thrown(IOException)
        e.message.startsWith("Can't migrate cache DB:")
        e.message.contains('NXF_LEGACY_CACHE')
        !mvStore

        when:
        blocker.parent.deleteDir()
        def store = newStore('run_2').open()
        then:
        hasEntries(store)

        cleanup:
        store?.close()
    }

    def 'should delete entries in a leveldb cache opened for read' () {
        given:
        createCache(true)

        when:
        def store = newStore().openForRead()
        store.deleteEntry(key(1))
        store.close()
        and:
        store = newStore().openForRead()
        then:
        store.getEntry(key(1)) == null
        store.getEntry(key(2)) != null
        store.iterateIndex().size() == 10
        !mvStore

        cleanup:
        store?.close()
    }

    def 'should not create anything when the session does not exist' () {
        when:
        newStore().openForRead()
        then:
        def e = thrown(AbortOperationException)
        e.message.startsWith('Missing cache index file:')
        !Files.exists(dataDir)
    }

    def 'should release the lock when the open fails' () {
        given: 'an index without the entries'
        createCache(false)
        Files.delete(dataDir.resolve('db.mv'))

        when:
        newStore().openForRead()
        then:
        def e = thrown(AbortOperationException)
        e.message.startsWith('Missing cache DB:')
        !mvStore

        when:
        def store = newStore().open()
        then:
        mvStore

        cleanup:
        store?.close()
    }

    @Unroll
    def 'should report a locked session: first=#FIRST second=#SECOND' () {
        given:
        createCache(false)
        def holder = newStore()."$FIRST"()

        when:
        newStore()."$SECOND"()
        then:
        def e = thrown(IOException)
        e.message.startsWith("Unable to acquire lock on session with ID $SESSION")

        when:
        holder.close()
        def store = newStore()."$SECOND"()
        then:
        noExceptionThrown()

        cleanup:
        store?.close()

        where:
        [FIRST, SECOND] << [['open', 'openForRead'], ['open', 'openForRead']].combinations()
    }

    def 'should keep the lock when the same process fails to open the session again' () {
        given:
        def holder = newStore().open()
        def source = folder.resolve('TryLock.java')
        source.text = '''
            public class TryLock { public static void main(String[] args) throws Exception {
                System.out.print(new java.io.RandomAccessFile(args[0], "rw").getChannel().tryLock() != null);
            } }'''
        def java = Path.of(System.getProperty('java.home'), 'bin/java')

        when:
        newStore().open()
        then:
        thrown(IOException)

        when:
        def acquired = [java, source, dataDir.resolve('db.lock')].collect { it.toString() }.execute().text
        then:
        acquired == 'false'

        cleanup:
        holder?.close()
    }

    def 'should report a session locked by an earlier version' () {
        given:
        createCache(true)
        def source = folder.resolve('Lock.java')
        source.text = '''
            public class Lock { public static void main(String[] args) throws Exception {
                var lock = new java.io.RandomAccessFile(args[0], "rw").getChannel().lock();
                System.out.println("locked");
                System.in.read();
            } }'''
        def java = Path.of(System.getProperty('java.home'), 'bin/java')
        def earlier = [java, source, dataDir.resolve('db/LOCK')].collect { it.toString() }.execute()
        assert earlier.inputStream.newReader().readLine() == 'locked'

        when:
        newStore('run_2').open()
        then:
        def e = thrown(IOException)
        e.message.startsWith("Unable to acquire lock on session with ID $SESSION")
        !mvStore

        cleanup:
        earlier?.destroyForcibly()?.waitFor()
    }

    def 'should report a corrupt cache file' () {
        given:
        createCache(false)
        def file = dataDir.resolve('db.mv')
        file.text = 'garbage'

        when:
        newStore().open()
        then:
        def e = thrown(IOException)
        e.message.startsWith("Can't open cache DB:")
        e.message.contains('Cause: ')
        e.message.contains('If the file is damaged, delete it')
        !e.message.contains('NXF_CACHE_DIR')
        file.text == 'garbage'
        and: 'the index of the previous run is kept'
        Files.size(dataDir.resolve('index.run_1')) > 0

        when:
        Files.delete(file)
        def store = newStore().open()
        then:
        noExceptionThrown()

        cleanup:
        store?.close()
    }

    @Unroll
    def 'should drop the session: closed=#CLOSED' () {
        given:
        createCache(true)
        def store = newStore().open()

        when:
        if( CLOSED ) store.close()
        store.drop()
        then:
        !Files.exists(dataDir)

        where:
        CLOSED << [true, false]
    }

}
