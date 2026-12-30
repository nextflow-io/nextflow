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
import java.nio.file.attribute.BasicFileAttributes

import ch.qos.logback.classic.Logger
import ch.qos.logback.classic.spi.ILoggingEvent
import ch.qos.logback.core.read.ListAppender
import com.google.common.hash.HashCode
import nextflow.Session
import nextflow.exception.ProcessException
import nextflow.file.FileHolder
import nextflow.lineage.LinStoreFactory
import nextflow.processor.TaskResolver
import nextflow.processor.TaskRun
import nextflow.util.CacheHelper
import nextflow.util.CacheHelper.HashMode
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

}
