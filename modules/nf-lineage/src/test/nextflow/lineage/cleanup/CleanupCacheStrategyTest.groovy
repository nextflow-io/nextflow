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

import com.google.common.hash.HashCode
import nextflow.processor.TaskEntry
import nextflow.processor.TaskResolver
import nextflow.processor.TaskRun
import spock.lang.Specification

class CleanupCacheStrategyTest extends Specification {

    def 'should resume a task normally when none of its outputs were deleted' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def key = HashCode.fromInt(1)
        def task = Mock(TaskRun)
        def entry = Stub(TaskEntry)
        def delegate = Mock(TaskResolver)
        def deleted = Mock(DeletedOutputs)
        def resolver = new CleanupCacheStrategy.Resolver(delegate, deleted)

        when:
        def result = resolver.resume(task, key, workDir, entry)
        then:
        1 * deleted.anyDeleted(key) >> false
        1 * delegate.resume(task, key, workDir, entry) >> true
        0 * deleted.register(_)
        result

        cleanup:
        workDir.deleteDir()
    }

    def 'should not resume a task normally when any of its outputs were deleted' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def key = HashCode.fromInt(1)
        def output = workDir.resolve('data.bam')
        def task = Mock(TaskRun)
        def entry = Stub(TaskEntry)
        def delegate = Mock(TaskResolver)
        def deleted = Mock(DeletedOutputs)
        def resolver = new CleanupCacheStrategy.Resolver(delegate, deleted)

        when:
        def result = resolver.resume(task, key, workDir, entry)
        then:
        1 * deleted.anyDeleted(key) >> true
        1 * deleted.register(_) >> [output]
        1 * deleted.isPublishedUpToDate(_) >> true
        1 * task.setDeletedOutputs([output] as Set)
        then:
        1 * delegate.resume(task, key, workDir, entry) >> true
        result

        cleanup:
        workDir.deleteDir()
    }

    def 'should re-execute a task when its deleted outputs cannot be resumed' () {
        given:
        def workDir = Files.createTempDirectory('test')
        def key = HashCode.fromInt(1)
        def output = workDir.resolve('data.bam')
        def task = Mock(TaskRun)
        def entry = Stub(TaskEntry)
        def delegate = Mock(TaskResolver)
        def deleted = Mock(DeletedOutputs)
        def resolver = new CleanupCacheStrategy.Resolver(delegate, deleted)

        when:
        def result = resolver.resume(task, key, workDir, entry)
        then:
        1 * deleted.anyDeleted(key) >> true
        1 * deleted.register(_) >> [output]
        1 * deleted.isPublishedUpToDate(_) >> false
        1 * deleted.unregister([output] as Set)
        0 * delegate.resume(_, _, _, _)
        !result

        cleanup:
        workDir.deleteDir()
    }

}
