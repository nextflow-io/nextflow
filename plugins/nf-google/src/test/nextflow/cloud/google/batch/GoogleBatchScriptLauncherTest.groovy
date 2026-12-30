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

package nextflow.cloud.google.batch

import java.nio.file.Paths

import com.google.cloud.storage.contrib.nio.CloudStorageFileSystem
import nextflow.cloud.google.GoogleOpts
import nextflow.cloud.google.batch.client.BatchConfig
import nextflow.processor.TaskBean
import nextflow.processor.TaskRun
import spock.lang.Specification
import spock.lang.Unroll

/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class GoogleBatchScriptLauncherTest extends Specification{

    @Unroll
    def 'should convert to container path' () {
        given:
        def launcher = new GoogleBatchScriptLauncher()

        expect:
        def path = CloudStorageFileSystem.forBucket(BUCKET).getPath(PATH)
        launcher.toContainerMount(path, PARENT) == EXPECTED
        and:
        launcher.getContainerMounts() == [MOUNTS]
        where:
        BUCKET  | PATH          | PARENT    | EXPECTED                              | MOUNTS
        'foo'   | '/'           | false     | Paths.get('/mnt/disks/foo')           | '/mnt/disks/foo:/mnt/disks/foo:rw'
        'foo'   | '/some/dir'   | false     | Paths.get('/mnt/disks/foo/some/dir')  | '/mnt/disks/foo/some/dir:/mnt/disks/foo/some/dir:rw'
        'foo'   | '/some/dir'   | true      | Paths.get('/mnt/disks/foo/some/dir')  | '/mnt/disks/foo/some:/mnt/disks/foo/some:rw'
    }

    def 'should compute volume mounts' () {
        given:
        def launcher = new GoogleBatchScriptLauncher()
        launcher.config = Mock(GoogleOpts) {
            getBatch() >> Mock(BatchConfig) {
                getGcsfuseOptions() >> ['-o rw', '-implicit-dirs', '-o allow_other', '--uid=1000']
            }
            getProjectId() >> 'my-project'
            enableRequesterPaysBuckets >> true
        }
        and:
        def PATH1 = CloudStorageFileSystem.forBucket('alpha').getPath('/data/sample1.bam')
        def PATH2 = CloudStorageFileSystem.forBucket('alpha').getPath('/data/sample2.bam')
        def PATH3 = CloudStorageFileSystem.forBucket('omega').getPath('/data/sample3.bam')

        expect:
        launcher.toContainerMount(PATH1) == Paths.get('/mnt/disks/alpha/data/sample1.bam')
        launcher.toContainerMount(PATH2) == Paths.get('/mnt/disks/alpha/data/sample2.bam')
        launcher.toContainerMount(PATH3) == Paths.get('/mnt/disks/omega/data/sample3.bam')

        and:
        def containerMounts = launcher.getContainerMounts()
        and:
        containerMounts.size() == 2
        containerMounts[0] == '/mnt/disks/alpha/data:/mnt/disks/alpha/data:rw'
        containerMounts[1] == '/mnt/disks/omega/data/sample3.bam:/mnt/disks/omega/data/sample3.bam:rw'

        and:
        def volumes = launcher.getVolumes()
        and:
        volumes.size() == 2
        volumes[0].getGcs().getRemotePath() == 'alpha'
        volumes[0].getMountPath() == '/mnt/disks/alpha'
        volumes[0].getMountOptionsList() == ['-o rw', '-implicit-dirs', '-o allow_other', '--uid=1000', '--billing-project my-project']
        volumes[1].getGcs().getRemotePath() == 'omega'
        volumes[1].getMountPath() == '/mnt/disks/omega'
        volumes[1].getMountOptionsList() == ['-o rw', '-implicit-dirs', '-o allow_other', '--uid=1000', '--billing-project my-project']
    }

    def 'should return target files in remote work dir' () {
        given:
        def launcher = new GoogleBatchScriptLauncher()
        def workDir = CloudStorageFileSystem.forBucket('my-bucket').getPath('/work/dir')
        launcher.@remoteWorkDir = workDir

        expect:
        launcher.targetInputFile() == workDir.resolve(TaskRun.CMD_INFILE)
        launcher.targetScriptFile() == workDir.resolve(TaskRun.CMD_SCRIPT)
        launcher.targetWrapperFile() == workDir.resolve(TaskRun.CMD_RUN)
        launcher.targetStageFile() == workDir.resolve(TaskRun.CMD_STAGE)
    }

    def 'should export the config env in the task wrapper' () {
        given:
        def workDir = CloudStorageFileSystem.forBucket('my-bucket').getPath('/work/dir')
        def bean = new TaskBean(
                name: 'foo',
                workDir: workDir,
                targetDir: workDir,
                script: 'echo hello',
                containerImage: 'ubuntu:latest',
                containerEnabled: true,
                containerNative: true,
                environment: [MY_ENV_VAR: 'my_value'] )

        when:
        def launcher = new GoogleBatchScriptLauncher(bean, null)
        then:
        launcher.makeBinding().task_env == 'export MY_ENV_VAR="my_value"\n'
    }

    def 'should link a local input where it is' () {
        given:
        def LOCAL = Paths.get('/mnt/shared/ref.fa')
        def bucket = CloudStorageFileSystem.forBucket('alpha')
        def bean = new TaskBean(
            workDir: bucket.getPath('/work/dir'),
            targetDir: bucket.getPath('/work/dir'),
            inputFiles: ['ref.fa': LOCAL, 'a.bam': bucket.getPath('/data/a.bam')] )

        when:
        def launcher = new GoogleBatchScriptLauncher(bean, null)
        then:
        bean.inputFiles['ref.fa'] == LOCAL
        bean.inputFiles['a.bam'] == Paths.get('/mnt/disks/alpha/data/a.bam')
        and:
        def script = launcher.copyStrategy.getStageInputFilesScript(bean.inputFiles)
        script.contains('test -e /mnt/shared/ref.fa || { echo "Input file not accessible on host $(hostname): "/mnt/shared/ref.fa >&2; exit 1; }\nln -sfn /mnt/shared/ref.fa ref.fa')
        script.contains('ln -sfn /mnt/disks/alpha/data/a.bam a.bam')
        !script.contains('test -e /mnt/disks')
    }

    @Unroll
    def 'should copy the task command files whatever the stage-in mode: #MODE' () {
        given:
        def bucket = CloudStorageFileSystem.forBucket('alpha')
        def bean = new TaskBean(
            workDir: bucket.getPath('/work/dir'),
            targetDir: bucket.getPath('/work/dir'),
            stageInMode: MODE,
            statsEnabled: true,
            input: 'some stdin',
            inputFiles: ['a.bam': bucket.getPath('/data/a.bam')] )

        when:
        def launcher = new GoogleBatchScriptLauncher(bean, null)
        def script = launcher.copyStrategy.getStageInputFilesScript(bean.inputFiles)
        then:
        script.contains('cp -fRL /mnt/disks/alpha/work/dir/.command.sh .command.sh')
        script.contains('cp -fRL /mnt/disks/alpha/work/dir/.command.run .command.run')
        script.contains('cp -fRL /mnt/disks/alpha/work/dir/.command.in .command.in')
        and:
        script.contains(DATA)

        where:
        MODE        | DATA
        null        | 'ln -sfn /mnt/disks/alpha/data/a.bam a.bam'
        'symlink'   | 'ln -sfn /mnt/disks/alpha/data/a.bam a.bam'
        'copy'      | 'cp -fRL /mnt/disks/alpha/data/a.bam a.bam'
    }

    def 'should only stage the command script when trace and stdin are not required' () {
        given:
        def bucket = CloudStorageFileSystem.forBucket('alpha')
        def bean = new TaskBean(
            workDir: bucket.getPath('/work/dir'),
            targetDir: bucket.getPath('/work/dir'),
            stageInMode: 'symlink' )

        when:
        def launcher = new GoogleBatchScriptLauncher(bean, null)
        def script = launcher.copyStrategy.getStageInputFilesScript(bean.inputFiles)
        then:
        bean.inputFiles.keySet() == [TaskRun.CMD_SCRIPT] as Set
        script.contains('cp -fRL /mnt/disks/alpha/work/dir/.command.sh .command.sh')
        !script.contains('ln -sfn')
    }

}
