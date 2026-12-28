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

import ch.qos.logback.classic.Level
import ch.qos.logback.classic.Logger
import ch.qos.logback.classic.spi.ILoggingEvent
import ch.qos.logback.core.read.ListAppender
import com.esotericsoftware.kryo.KryoException
import com.google.common.hash.HashCode
import nextflow.cache.CacheDB
import nextflow.cache.DefaultCacheStore
import nextflow.executor.CachedTaskHandler
import nextflow.processor.TaskContext
import nextflow.processor.TaskEntry
import nextflow.processor.TaskId
import nextflow.processor.TaskProcessor
import nextflow.processor.TaskHandler
import nextflow.processor.TaskRun
import nextflow.script.BodyDef
import nextflow.script.ProcessConfig
import nextflow.trace.TraceRecord
import nextflow.util.CacheHelper
import nextflow.util.KryoHelper
import nextflow.util.KryoHelperCompatTest
import java.nio.file.Paths
import nextflow.util.HashBuilder
import spock.lang.Specification
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class CacheDBTest extends Specification {


    def 'should save and read a task entry in the cache db' () {

        setup:
        def folder = Files.createTempDirectory('test')
        def uuid = UUID.randomUUID()
        def hash = CacheHelper.hasher('x').hash()
        def runName = 'test_1'

        // -- the session object
        def store = new DefaultCacheStore(uuid, runName, folder)
        def cache = new CacheDB(store)

        // -- the processor mock
        def proc = Mock(TaskProcessor)
        proc.getTaskBody() >> new BodyDef(null,'source')
        proc.getConfig() >> new ProcessConfig([:])

        // -- the task context
        def ctx = new TaskContext()
        ctx.setHolder( [X: 10, Y: 'Hello'] )

        // -- the task mock
        def task = Mock(TaskRun)
        task.getProcessor() >> proc
        task.getHash() >> hash
        task.getId() >> TaskId.of(2)

        when:
        cache.open()
        then:
        folder.resolve("cache/$uuid/db").exists()
        folder.resolve("cache/$uuid/index.$runName").exists()

        when:
        def trace = new TraceRecord([task_id: 1, process: 'foo', exit: 0])
        def handler = new CachedTaskHandler(task, trace)
        cache.writeTaskEntry0( handler, trace )
        then:
        1 * proc.isCacheable() >> true
        1 * task.hasCacheableValues() >> true
        1 * task.getContext() >> ctx

        when:
        def entry = cache.getTaskEntry(hash, proc)
        then:
        entry instanceof TaskEntry
        entry.trace instanceof TraceRecord
        entry.trace.get('task_id') == 2   // task_id is taken from the current TaskRun
        entry.trace.get('process') == 'foo'
        entry.trace.get('exit') == 0
        entry.context instanceof TaskContext
        entry.context.X == 10
        entry.context.Y == 'Hello'

        cleanup:
        cache?.close()
        folder?.deleteDir()
    }


    def 'should fail to read an entry whose context holds a type that is no longer supported' () {
        given:
        def folder = Files.createTempDirectory('test')
        def hash = CacheHelper.hasher('x').hash()
        def store = new DefaultCacheStore(UUID.randomUUID(), 'test_1', folder)
        def cache = new CacheDB(store).open()
        def proc = Mock(TaskProcessor)
        and: 'a context written by a previous version, holding an AtomicInteger'
        def context = KryoHelperCompatTest.golden().get('ALL')
        def trace = new TraceRecord([task_id: 1, process: 'foo', exit: 0])
        store.putEntry(hash, KryoHelper.serialize([trace.serialize(), context, 1]))

        when:
        cache.getTaskEntry(hash, proc)
        then:
        def e = thrown(KryoException)
        e.message.contains('java.util.concurrent.atomic.AtomicInteger')

        cleanup:
        cache?.close()
        folder?.deleteDir()
    }

    private makeTaskHandler(HashCode hash, Map record, Map context=null) {

        // -- the processor mock
        def proc = Mock(TaskProcessor)
        proc.getTaskBody() >> new BodyDef(null,'source')
        proc.getConfig() >> new ProcessConfig([:])

        // -- the task context
        def ctx = new TaskContext()
        if( context )
            ctx.setHolder(context)

        // -- the task mock
        def task = Mock(TaskRun)
        task.getProcessor() >> proc
        task.getHash() >> hash

        def trace = new TraceRecord()
        return new CachedTaskHandler(task, trace)

    }

    def 'should write some tasks and iterate over them' () {

        setup:
        def folder = Files.createTempDirectory('test')
        def uuid = UUID.randomUUID()
        def hash1 = CacheHelper.hasher('x').hash()
        def hash2 = CacheHelper.hasher('x').hash()
        def hash3 = CacheHelper.hasher('x').hash()
        def runName = 'test_1'
        def trace = Mock(TraceRecord)
        and:
        def store = new DefaultCacheStore(uuid, runName, folder)

        when:
        def cache = new CacheDB(store).open()

        def h1 = makeTaskHandler(hash1, [task_id: 1, process: 'foo', exit: 0])
        cache.writeTaskEntry0(h1, h1.traceRecord)
        cache.writeTaskIndex0(h1)

        def h2 = makeTaskHandler(hash2, [task_id: 2, process: 'bar', exit: 0])
        cache.writeTaskEntry0(h2, h1.traceRecord)
        cache.writeTaskIndex0(h2)

        def h3 = makeTaskHandler(hash3, [task_id: 3, process: 'baz', exit: 1])
        cache.writeTaskEntry0(h3, h1.traceRecord)
        cache.writeTaskIndex0(h3)

        // done
        cache.close()

        then:
        noExceptionThrown()


        when:
        cache.openForRead()
        def items = []
        cache.eachRecord { k, v -> items << ( [hash: k, record: v] ) }
        cache.close()
        then:
        items.size() == 3
        items[0].hash == hash1
        items[1].hash == hash2
        items[2].hash == hash3


        cleanup:
        folder?.deleteDir()

    }

    def 'the refcount read-modify-write goes through updateEntry, a new entry through putEntry' () {
        given:
        def hash = CacheHelper.hasher('x').hash()
        def record = [new TraceRecord([task_id:1]).serialize(), null, 1]
        def store = Mock(CacheStore)
        def cache = new CacheDB(store)

        when: 'the reference count of an existing entry is bumped'
        cache.incTaskEntry(hash)
        then: 'it is an update of the record just read -- a composite store must not treat it as new'
        1 * store.getEntry(hash) >> KryoHelper.serialize(record)
        1 * store.updateEntry(hash, _)
        0 * store.putEntry(_, _)

        when: 'the reference count is decremented but the entry survives'
        cache.removeTaskEntry(hash)
        then:
        1 * store.getEntry(hash) >> KryoHelper.serialize([record[0], null, 2])
        1 * store.updateEntry(hash, _)
        0 * store.putEntry(_, _)

        when: 'a brand new entry is recorded'
        def proc = Mock(TaskProcessor) { getConfig() >> new ProcessConfig([:]) }
        def task = Mock(TaskRun) { getProcessor() >> proc; getHash() >> hash }
        cache.writeTaskEntry0(new CachedTaskHandler(task, new TraceRecord()), new TraceRecord([task_id:1]))
        then: 'it must go to the writable store, so it is a plain putEntry'
        1 * store.putEntry(hash, _)
        0 * store.updateEntry(_, _)
    }

    def 'updateEntry defaults to putEntry for a store that does not override it' () {
        given:
        def store = Spy(DefaultCacheStore, constructorArgs: [UUID.randomUUID(), 'r', Files.createTempDirectory('test')])
        def hash = CacheHelper.hasher('x').hash()

        when:
        store.open()
        store.updateEntry(hash, 'hello'.bytes)
        then:
        1 * store.putEntry(hash, _)
        and:
        new String(store.getEntry(hash)) == 'hello'

        cleanup:
        store?.close()
    }


    def 'a failed async cache write is logged, not silently swallowed' () {
        given: 'a store whose write throws (e.g. a transient cloud error)'
        def store = Stub(CacheStore) {
            writeIndex(_, _) >> { throw new RuntimeException('s3 boom') }
        }
        def cache = new CacheDB(store)
        and: 'capture CacheDB logs'
        def logger = (Logger) org.slf4j.LoggerFactory.getLogger(CacheDB)
        def appender = new ListAppender<ILoggingEvent>()
        appender.start()
        logger.addAppender(appender)

        when:
        cache.cacheTaskAsync(Mock(TaskHandler) { getTask() >> new TaskRun(hash: HashCode.fromInt(1)) })
        cache.close()   // close() awaits the writer agent, so the failing write has already run

        then: 'the failure surfaced as a WARN instead of being swallowed by the agent'
        appender.list.any { it.level == Level.WARN && it.formattedMessage.contains('Unable to persist cache record') }

        cleanup:
        logger.detachAppender(appender)
    }

    def 'records a completed attempt under the task hash, and a failed one under a key of its own' () {
        given:
        def hash = HashCode.fromInt(100)
        def task = { String dir -> new TaskRun(hash: hash, workDir: Paths.get("/work/ab/$dir")) }
        def failed = new TraceRecord([status: 'FAILED'])

        expect:
        CacheDB.entryKey(task('cdef-2'), new TraceRecord([status: 'COMPLETED'])) == hash
        and: 'keyed by the attempt suffix of the work dir'
        CacheDB.entryKey(task('cdef'), failed) == HashBuilder.defaultHasher().putBytes(hash.asBytes()).putInt(-1).hash()
        CacheDB.entryKey(task('cdef-3'), failed) == HashBuilder.defaultHasher().putBytes(hash.asBytes()).putInt(-3).hash()
    }

    def 'writes the entry and the index row of an attempt under the same key, on completion' () {
        given:
        def store = Mock(CacheStore)
        def cache = new CacheDB(store)
        def proc = Mock(TaskProcessor) { getTaskBody() >> new BodyDef(null,'source'); getConfig() >> new ProcessConfig([:]) }
        def task = new TaskRun(hash: HashCode.fromInt(100), workDir: Paths.get('/work/ab/cdef-2'), processor: proc)
        def handler = Mock(TaskHandler) { getTask() >> task }
        def trace = new TraceRecord([status: 'FAILED'])
        def key = CacheDB.entryKey(task, trace)

        when:
        cache.putIndexAsync(handler)
        cache.putTaskAsync(handler, trace)
        cache.close()

        then:
        1 * store.putEntry(key, _)
        1 * store.writeIndex(key, false)
        0 * store.writeIndex(task.hash, _)
    }

    def 'a replaced entry keeps the references of the runs that listed it' () {
        given:
        def folder = Files.createTempDirectory('test')
        def cache = new CacheDB(new DefaultCacheStore(UUID.randomUUID(), 'test_1', folder)).open()
        def hash = HashCode.fromInt(100)
        def proc = Mock(TaskProcessor) { getConfig() >> new ProcessConfig([:]) }
        def handler = { String dir -> new CachedTaskHandler(Mock(TaskRun) { getProcessor() >> proc; getHash() >> hash; getWorkDir() >> Paths.get(dir) }, new TraceRecord()) }

        when: 'a completed task is re-executed, e.g. its outputs could not be resumed'
        cache.writeTaskEntry0(handler('/work/ab/cdef'), new TraceRecord([status: 'COMPLETED', workdir: '/work/ab/cdef']))
        cache.writeTaskEntry0(handler('/work/ab/cdef-2'), new TraceRecord([status: 'COMPLETED', workdir: '/work/ab/cdef-2']))
        then:
        cache.getTraceRecord(hash).workDir == '/work/ab/cdef-2'
        and: 'cleaning one of the two runs keeps the entry'
        !cache.removeTaskEntry(hash)
        cache.removeTaskEntry(hash)

        cleanup:
        cache?.close()
        folder?.deleteDir()
    }

    def 'a re-execution into an unsuffixed dir after manual work eviction keeps existing references' () {
        given:
        def folder = Files.createTempDirectory('test')
        def uuid = UUID.randomUUID()
        def hash = HashCode.fromInt(200)
        def workDir = '/work/ab/cdef'
        def proc = Mock(TaskProcessor) { getConfig() >> new ProcessConfig([:]) }
        def handler = { new CachedTaskHandler(Mock(TaskRun) { getProcessor() >> proc; getHash() >> hash; getWorkDir() >> Paths.get(workDir) }, new TraceRecord()) }

        when: 'run 1 writes the entry and run 2 resumes it'
        def run1 = new CacheDB(new DefaultCacheStore(uuid, 'run_1', folder)).open()
        run1.writeTaskEntry0(handler(), new TraceRecord([status: 'COMPLETED', workdir: workDir]))
        run1.writeTaskIndex0(handler(), false)
        run1.close()

        def run2 = new CacheDB(new DefaultCacheStore(uuid, 'run_2', folder)).open()
        assert run2.getTaskEntry(hash, proc) != null
        run2.writeTaskIndex0(handler(), true)
        run2.incTaskEntry(hash)
        run2.close()

        and: 'clean removes run 1, leaving run 2 as the sole owner (refCount == 1)'
        def clean1 = new CacheDB(new DefaultCacheStore(uuid, 'run_1', folder)).openForRead()
        assert !clean1.removeTaskEntry(hash)
        clean1.close()

        and: 'the work dir is deleted manually and run 3 resumes, probes the entry, and re-executes into the same unsuffixed path'
        def run3 = new CacheDB(new DefaultCacheStore(uuid, 'run_3', folder)).open()
        assert run3.getTaskEntry(hash, proc) != null
        run3.writeTaskEntry0(handler(), new TraceRecord([status: 'COMPLETED', workdir: workDir]))
        run3.writeTaskIndex0(handler(), false)
        run3.close()

        and: 'clean removes run 2 while run 3 still owns the recreated unsuffixed work dir'
        def clean2 = new CacheDB(new DefaultCacheStore(uuid, 'run_2', folder)).openForRead()
        def deletedOnClean2 = clean2.removeTaskEntry(hash)
        clean2.close()

        then: 'cleaning run 2 must not drop the entry still referenced by run 3'
        !deletedOnClean2
        when: 'run 4 checks the cache and run 3 is finally cleaned'
        def clean3 = new CacheDB(new DefaultCacheStore(uuid, 'run_3', folder)).openForRead()
        def stillPresent = clean3.getTaskEntry(hash, proc) != null
        def deletedOnClean3 = clean3.removeTaskEntry(hash)
        clean3.close()

        then:
        stillPresent
        deletedOnClean3

        cleanup:
        folder?.deleteDir()
    }

    def 'preserves reference counts across 1000 retain, resume, evict-work, clean and reopen histories' () {
        given:
        def folder = Files.createTempDirectory('test')
        def uuid = UUID.randomUUID()
        def hash = HashCode.fromInt(300)
        def workDir = folder.resolve('work/ab/cdef')
        def proc = Mock(TaskProcessor) { getConfig() >> new ProcessConfig([:]) }
        def handler = { new CachedTaskHandler(Mock(TaskRun) { getProcessor() >> proc; getHash() >> hash; getWorkDir() >> workDir }, new TraceRecord()) }
        def rng = new Random(42L)
        def activeRuns = new ArrayDeque<String>()
        int runSeq = 0
        int prematureDeletes = 0

        when:
        for( int step = 0; step < 1_000; step++ ) {
            int op = rng.nextInt(4)
            if( activeRuns.isEmpty() || op == 0 ) {
                // new or resumed execution
                def runName = "run_${++runSeq}"
                def db = new CacheDB(new DefaultCacheStore(uuid, runName, folder)).open()
                def existing = db.getTaskEntry(hash, proc)
                if( existing != null && Files.exists(workDir) ) {
                    db.writeTaskIndex0(handler(), true)
                    db.incTaskEntry(hash)
                }
                else {
                    Files.createDirectories(workDir)
                    db.writeTaskEntry0(handler(), new TraceRecord([status: 'COMPLETED', workdir: workDir.toString()]))
                    db.writeTaskIndex0(handler(), false)
                }
                db.close()
                activeRuns.addLast(runName)
            }
            else if( op == 1 ) {
                // simulate manual work dir eviction while index rows still exist
                if( Files.exists(workDir) )
                    workDir.deleteDir()
            }
            else {
                // clean oldest surviving run
                def runName = activeRuns.removeFirst()
                def db = new CacheDB(new DefaultCacheStore(uuid, runName, folder)).openForRead()
                def deleted = db.removeTaskEntry(hash)
                db.close()
                if( deleted ) {
                    if( !activeRuns.isEmpty() )
                        prematureDeletes++
                    if( Files.exists(workDir) )
                        workDir.deleteDir()
                }
            }
        }
        and: 'release all remaining active runs'
        boolean finalDeleted = false
        while( !activeRuns.isEmpty() ) {
            def runName = activeRuns.removeFirst()
            def db = new CacheDB(new DefaultCacheStore(uuid, runName, folder)).openForRead()
            def deleted = db.removeTaskEntry(hash)
            db.close()
            if( deleted ) {
                if( !activeRuns.isEmpty() )
                    prematureDeletes++
                finalDeleted = true
                if( Files.exists(workDir) )
                    workDir.deleteDir()
            }
        }

        then:
        prematureDeletes == 0
        finalDeleted
        !Files.exists(workDir)

        cleanup:
        folder?.deleteDir()
    }

    def 'reads the entry it replaces only for a later attempt' () {
        given:
        def store = Mock(CacheStore)
        def cache = new CacheDB(store)
        def proc = Mock(TaskProcessor) { getConfig() >> new ProcessConfig([:]) }
        def task = new TaskRun(hash: HashCode.fromInt(100), workDir: Paths.get(DIR), processor: proc)

        when:
        cache.writeTaskEntry0(new CachedTaskHandler(task, new TraceRecord()), new TraceRecord([status: 'COMPLETED']))
        then:
        READS * store.getEntry(task.hash)
        1 * store.putEntry(task.hash, _)

        where:
        DIR                 | READS
        '/work/ab/cdef'     | 0
        '/work/ab/cdef-2'   | 1
    }

    def 'a task without a trace record is logged, without failing the run' () {
        given:
        def store = Mock(CacheStore)
        def cache = new CacheDB(store)
        def handler = Mock(TaskHandler) { getTask() >> new TaskRun(hash: HashCode.fromInt(1), workDir: Paths.get('/work/ab/cdef')) }
        and:
        def logger = (Logger) org.slf4j.LoggerFactory.getLogger(CacheDB)
        def appender = new ListAppender<ILoggingEvent>()
        appender.start()
        logger.addAppender(appender)

        when: 'the trace record could not be built, see TaskHandler#safeTraceRecord'
        cache.putTaskAsync(handler, null)
        cache.close()

        then:
        noExceptionThrown()
        0 * store.putEntry(_, _)
        0 * store.writeIndex(_, _)
        appender.list.any { it.level == Level.WARN && it.formattedMessage.contains('Unable to persist cache record') }

        cleanup:
        logger.detachAppender(appender)
    }

}
