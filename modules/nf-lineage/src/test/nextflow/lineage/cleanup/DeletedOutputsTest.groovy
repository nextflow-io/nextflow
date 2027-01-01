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


package nextflow.lineage.cleanup

import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.attribute.BasicFileAttributes
import java.nio.file.attribute.FileTime
import java.time.Instant
import java.time.ZoneOffset

import ch.qos.logback.classic.Logger
import ch.qos.logback.classic.spi.ILoggingEvent
import ch.qos.logback.core.read.ListAppender
import com.google.common.hash.HashCode
import nextflow.Session
import nextflow.exception.ProcessException
import nextflow.file.FileHolder
import nextflow.lineage.LinStore
import nextflow.lineage.LinStoreFactory
import nextflow.lineage.model.v1beta1.FileOutput
import nextflow.processor.TaskHandler
import nextflow.processor.TaskResolver
import nextflow.processor.TaskRun
import nextflow.util.CacheHelper
import nextflow.util.CacheHelper.HashMode
import nextflow.trace.event.TaskEvent
import org.slf4j.LoggerFactory
import spock.lang.Specification
import spock.lang.Timeout

class DeletedOutputsTest extends Specification {

    def 'should hash a deleted file the same as the original file' () {
        given:
        def file = Files.createTempFile('test', '.txt')
        file.text = 'hello'
        def attrs = Files.readAttributes(file, BasicFileAttributes)
        def deleted = new DeletedOutputs.DeletedFile(file, attrs.size(), attrs.lastModifiedTime().toMillis(), null)

        expect:
        CacheHelper.hasher([new FileHolder(file)], mode).hash() == CacheHelper.hasher([deleted], mode).hash()

        cleanup:
        Files.deleteIfExists(file)

        where:
        mode << [HashMode.STANDARD, HashMode.LENIENT]
    }

    def 'should check whether any output recorded in lineage was deleted' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def a = workDir.resolve('a.txt'); a.text = 'a'
        def b = workDir.resolve('b.txt'); b.text = 'b'
        def key = HashCode.fromInt(1)
        def records = [
            ("${key}/a.txt".toString()): new FileOutput(path: a.toUriString(), size: 1),
            ("${key}/b.txt".toString()): new FileOutput(path: b.toUriString(), size: 1),
        ]
        def store = Stub(LinStore) {
            getSubKeys(key.toString()) >> { records.keySet().stream() }
            getSubKeys(_) >> { java.util.stream.Stream.empty() }
            load(_) >> { String k -> records[k] }
        }
        def deleted = new DeletedOutputs(null, store)

        expect:
        !deleted.anyDeleted(key)
        !deleted.anyDeleted(HashCode.fromInt(2))

        when:
        Files.delete(b)
        then:
        deleted.anyDeleted(key)
        !deleted.anyDeleted(HashCode.fromInt(2))
        deleted.files.isEmpty()

        cleanup:
        workDir.deleteDir()
    }

    @Timeout(10)
    def 'should fail to restore an input when an upstream restore fails to start' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def a = workDir.resolve('a.txt')
        def b = workDir.resolve('b.txt')
        def resolverA = Stub(TaskResolver) { workDirFor(_) >> { throw new IllegalStateException('boom') } }
        def resolverB = Stub(TaskResolver) { workDirFor(_) >> workDir.resolve('restore-b') }
        def taskA = Stub(TaskRun) { makeCopy() >> Stub(TaskRun) }
        def taskB = Stub(TaskRun) { makeCopy() >> Stub(TaskRun) { getInputFiles() >> [new FileHolder(a)] } }
        def producerA = new DeletedOutputs.Producer(taskA, HashCode.fromInt(1), workDir.resolve('task-a'), resolverA)
        def producerB = new DeletedOutputs.Producer(taskB, HashCode.fromInt(2), workDir.resolve('task-b'), resolverB)
        def deleted = new DeletedOutputs(null, null)
        deleted.files.put(a, new DeletedOutputs.DeletedFile(a, 1, null, producerA))
        deleted.files.put(b, new DeletedOutputs.DeletedFile(b, 1, null, producerB))
        def task = Stub(TaskRun) { getInputFiles() >> [new FileHolder(b)] }

        when:
        deleted.restoreInputs(task)
        then:
        def e = thrown(ProcessException)
        e.cause.message == 'boom'
        deleted.restoring.isEmpty()

        cleanup:
        workDir.deleteDir()
    }

    def 'should fail when a restored task does not reproduce a deleted input file' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def file = workDir.resolve('a_123.txt')
        def resolver = Mock(TaskResolver)
        def producer = new DeletedOutputs.Producer(Stub(TaskRun) { lazyName() >> 'A (1)'; makeCopy() >> Stub(TaskRun) }, HashCode.fromInt(1), workDir, resolver)
        def deleted = new DeletedOutputs(null, null)
        deleted.files.put(file, new DeletedOutputs.DeletedFile(file, 1, null, producer))
        def task = Stub(TaskRun) {
            lazyName() >> 'B (1)'
            getInputFiles() >> [new FileHolder(file)]
        }

        when:
        deleted.restoreInputs(task)
        then:
        1 * resolver.workDirFor(_) >> workDir.resolve('restore')
        1 * resolver.launch(_, _, _) >> { producer.future.complete(null) }
        def e = thrown(ProcessException)
        e.message == 'Unable to restore input file `a_123.txt` deleted by eager cleanup for task `B (1)` -- task `A (1)` did not produce it when re-executed -- output file names must be deterministic for tasks to be restored'

        cleanup:
        workDir.deleteDir()
    }

    def 'should restore a task under its own hash in the next free attempt directory' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def taskDir = Files.createDirectories(workDir.resolve('ab/cdef'))
        Files.createDirectories(workDir.resolve('ab/cdef-2'))
        def file = taskDir.resolve('a.txt')
        def key = HashCode.fromInt(1)
        def resolver = Mock(TaskResolver)
        def producer = new DeletedOutputs.Producer(Stub(TaskRun) { makeCopy() >> Stub(TaskRun) }, key, taskDir, resolver)
        def deleted = new DeletedOutputs(null, null)
        deleted.files.put(file, new DeletedOutputs.DeletedFile(file, 1, null, producer))
        def task = Stub(TaskRun) { getInputFiles() >> [new FileHolder(file)] }

        when:
        deleted.restoreInputs(task)
        then:
        1 * resolver.workDirFor(key) >> taskDir
        1 * resolver.launch(_, key, workDir.resolve('ab/cdef-3')) >> { file.text = 'a'; producer.future.complete(null) }
        Files.isDirectory(workDir.resolve('ab/cdef-3'))

        cleanup:
        workDir.deleteDir()
    }

    def 'should warn when eager cleanup is enabled without lineage' () {
        given:
        LinStoreFactory.reset()
        def logger = (Logger) LoggerFactory.getLogger(DeletedOutputs)
        def appender = new ListAppender<ILoggingEvent>()
        appender.start()
        logger.addAppender(appender)
        def session = Mock(Session) {
            getConfig() >> [cleanup: CLEANUP]
            isResumeMode() >> RESUME
        }

        when:
        def result = DeletedOutputs.get(session)
        then:
        result == null
        appender.list.any( e -> e.formattedMessage.startsWith('Eager cleanup is enabled without lineage') ) == WARN

        cleanup:
        logger.detachAppender(appender)
        LinStoreFactory.reset()

        where:
        CLEANUP | RESUME | WARN
        'eager' | false  | true
        'eager' | true   | true
        true    | false  | false
        null    | true   | false
    }

    static final long ORIGINAL_MTIME = 1_700_000_000_123L

    private static FileOutput publishedRecord(Path target, long size, long modifiedAt) {
        new FileOutput(
            path: target.toUriString(),
            size: size,
            modifiedAt: Instant.ofEpochMilli(modifiedAt).atOffset(ZoneOffset.UTC) )
    }

    def 'should restore a deleted file from an up-to-date published copy' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def taskDir = Files.createDirectories(workDir.resolve('work/ab/cdef'))
        def file = taskDir.resolve('a.txt')
        def published = Files.createDirectories(workDir.resolve('results')).resolve('a.txt')
        published.text = 'hello'
        def attrs = Files.readAttributes(published, BasicFileAttributes)
        def key = HashCode.fromInt(1)
        def resolver = Mock(TaskResolver)
        def producer = new DeletedOutputs.Producer(Stub(TaskRun), key, taskDir, resolver)
        def deletedFile = new DeletedOutputs.DeletedFile(file, 5, ORIGINAL_MTIME, producer)
        def deleted = new DeletedOutputs(null, null)
        deleted.files.put(file, deletedFile)
        deleted.publishedFiles = [ ("lid://${key}/a.txt".toString()): [ publishedRecord(published, 5, attrs.lastModifiedTime().toMillis()) ] ]
        def task = Stub(TaskRun) { getInputFiles() >> [new FileHolder(file)] }

        when:
        deleted.restoreInputs(task)
        then:
        0 * resolver.workDirFor(_)
        0 * resolver.launch(_, _, _)
        file.text == 'hello'
        Files.getLastModifiedTime(file).toMillis() == ORIGINAL_MTIME
        CacheHelper.hasher([new FileHolder(file)], HashMode.STANDARD).hash() == CacheHelper.hasher([deletedFile], HashMode.STANDARD).hash()
        taskDir.toFile().list() as List == ['a.txt']

        cleanup:
        workDir.deleteDir()
    }

    @Timeout(10)
    def 'should copy a published file only once when several tasks need it at the same time' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def taskDir = Files.createDirectories(workDir.resolve('work/ab/cdef'))
        def file = taskDir.resolve('a.txt')
        def published = Files.createDirectories(workDir.resolve('results')).resolve('a.txt')
        published.text = 'hello'
        def attrs = Files.readAttributes(published, BasicFileAttributes)
        def key = HashCode.fromInt(1)
        def resolver = Mock(TaskResolver)
        def producer = new DeletedOutputs.Producer(Stub(TaskRun), key, taskDir, resolver)
        def deleted = new DeletedOutputs(null, null)
        deleted.files.put(file, new DeletedOutputs.DeletedFile(file, 5, ORIGINAL_MTIME, producer))
        deleted.publishedFiles = [ ("lid://${key}/a.txt".toString()): [ publishedRecord(published, 5, attrs.lastModifiedTime().toMillis()) ] ]
        and:
        def logger = (Logger) LoggerFactory.getLogger(DeletedOutputs)
        def level = logger.level
        logger.level = ch.qos.logback.classic.Level.DEBUG
        def appender = new ListAppender<ILoggingEvent>()
        appender.start()
        logger.addAppender(appender)

        when:
        def start = new java.util.concurrent.CountDownLatch(1)
        def threads = (1..8).collect {
            Thread.start {
                start.await()
                deleted.restoreInputs(Stub(TaskRun) { getInputFiles() >> [new FileHolder(file)] })
            }
        }
        start.countDown()
        threads*.join()
        then:
        0 * resolver.launch(_, _, _)
        file.text == 'hello'
        appender.list.count( e -> e.formattedMessage.startsWith('Restored file deleted by eager cleanup from published copy') ) == 1
        taskDir.toFile().list() as List == ['a.txt']

        cleanup:
        logger.detachAppender(appender)
        logger.level = level
        workDir.deleteDir()
    }

    def 'should re-execute the producer when the published copy is not up to date' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def taskDir = Files.createDirectories(workDir.resolve('work/ab/cdef'))
        def file = taskDir.resolve('a.txt')
        def published = Files.createDirectories(workDir.resolve('results')).resolve('a.txt')
        published.text = 'hello'
        def attrs = Files.readAttributes(published, BasicFileAttributes)
        if( CHANGED )
            Files.setLastModifiedTime(published, FileTime.fromMillis(attrs.lastModifiedTime().toMillis() + 10_000))
        if( MISSING )
            Files.delete(published)
        def key = HashCode.fromInt(1)
        def resolver = Mock(TaskResolver)
        def producer = new DeletedOutputs.Producer(Stub(TaskRun) { makeCopy() >> Stub(TaskRun) }, key, taskDir, resolver)
        def deleted = new DeletedOutputs(null, null)
        deleted.files.put(file, new DeletedOutputs.DeletedFile(file, 5, ORIGINAL_MTIME, producer))
        deleted.publishedFiles = [ ("lid://${key}/a.txt".toString()): [ publishedRecord(published, 5, attrs.lastModifiedTime().toMillis()) ] ]
        def task = Stub(TaskRun) { getInputFiles() >> [new FileHolder(file)] }

        when:
        deleted.restoreInputs(task)
        then:
        1 * resolver.workDirFor(key) >> taskDir
        1 * resolver.launch(_, key, _) >> { file.text = 'rerun'; producer.future.complete(null) }
        file.text == 'rerun'

        cleanup:
        workDir.deleteDir()

        where:
        CHANGED | MISSING
        true    | false
        false   | true
    }

    def 'should reset the modification time of a re-executed output only if it has the same size' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def taskDir = Files.createDirectories(workDir.resolve('ab/cdef'))
        def file = taskDir.resolve('a.txt')
        def key = HashCode.fromInt(1)
        def resolver = Mock(TaskResolver)
        def producer = new DeletedOutputs.Producer(Stub(TaskRun) { makeCopy() >> Stub(TaskRun) }, key, taskDir, resolver)
        producer.outputs = [file] as Set
        def deletedFile = new DeletedOutputs.DeletedFile(file, 5, ORIGINAL_MTIME, producer)
        def deleted = new DeletedOutputs(null, null)
        deleted.files.put(file, deletedFile)
        def task = Stub(TaskRun) { getInputFiles() >> [new FileHolder(file)] }
        def restored = Stub(TaskRun) {
            getRestoreDir() >> taskDir
            isSuccess() >> true
        }
        def handler = Stub(TaskHandler) { getTask() >> restored }

        when:
        deleted.restoreInputs(task)
        then:
        1 * resolver.workDirFor(key) >> taskDir
        1 * resolver.launch(_, key, _) >> { file.text = CONTENT; deleted.onTaskComplete(new TaskEvent(handler, null)) }
        (Files.getLastModifiedTime(file).toMillis() == ORIGINAL_MTIME) == RESET
        (CacheHelper.hasher([new FileHolder(file)], HashMode.STANDARD).hash() == CacheHelper.hasher([deletedFile], HashMode.STANDARD).hash()) == RESET

        cleanup:
        workDir.deleteDir()

        where:
        CONTENT     | RESET
        'hello'     | true
        'hello!!'   | false
    }

}
