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

package nextflow.file

import java.nio.file.FileSystems
import java.nio.file.Files
import java.nio.file.NoSuchFileException
import java.nio.file.Path
import java.util.concurrent.CopyOnWriteArrayList
import java.util.concurrent.Semaphore

import groovy.util.logging.Slf4j
import nextflow.Session
import nextflow.exception.ProcessStageException
import spock.lang.Specification
import spock.lang.Timeout
import spock.util.environment.RestoreSystemProperties
import test.TestHelper
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
class FilePorterTest extends Specification {


    def 'should get the max retries value' () {

        when:
        def session = new Session()
        def porter = new FilePorter(session)
        then:
        porter.maxRetries == 3

        when:
        session = new Session([filePorter: [maxRetries: 88]])
        porter = new FilePorter(session)
        then:
        porter.maxRetries == 88

    }


    def 'should copy foreign files' () {

        given:
        def folder = Files.createTempDirectory('test')
        def session = new Session(workDir: folder)

        def foreign1 = TestHelper.createInMemTempFile('hola.txt', 'hola mundo!')
        def foreign2 = TestHelper.createInMemTempFile('ciao.txt', 'ciao mondo!')

        when:
        def porter = new FilePorter(session)
        def batch = porter.newBatch(folder)
        def file1 = batch.addToForeign(foreign1)
        def file2 = batch.addToForeign(foreign2)
        then:
        file1 != foreign1
        file1.name == foreign1.name
        and:
        file2 != foreign2
        file2.name == foreign2.name

        when:
        porter.transfer(batch)
        then:
        file1.name == 'hola.txt'
        file1.text == 'hola mundo!'
        file1.fileSystem == FileSystems.default
        and:
        file2.name == 'ciao.txt'
        file2.text == 'ciao mondo!'
        file2.fileSystem == FileSystems.default

        cleanup:
        folder?.deleteDir()
    }

    @Timeout(30)
    @RestoreSystemProperties
    def 'should not hang when concurrent batches share files and exceed the transfer pool' () {
        given:
        def RANGE = (0..19)
        System.setProperty('filePorter.debugDelay', '100')
        def folder = Files.createTempDirectory('test')
        def session = new Session(workDir: folder, threadPool: [FileTransfer: [maxThreads: 2]])

        // every batch also stages the shared files, last, so their transfers are still
        // queued behind the first batch when the other batches submit them
        List<Path> shared = (0..4).collect { TestHelper.createInMemTempFile("shared-${it}.txt", "shared ${it}") }
        List<Path> foreign1 = RANGE.collect { TestHelper.createInMemTempFile("hola-${it}.txt", "hola mundo ${it}") } + shared
        List<Path> foreign2 = RANGE.collect { TestHelper.createInMemTempFile("ciao-${it}.txt", "ciao mondo ${it}") } + shared
        List<Path> foreign3 = RANGE.collect { TestHelper.createInMemTempFile("helo-${it}.txt", "helo mondo ${it}") } + shared

        and:
        def porter = Spy(FilePorter, constructorArgs: [session])
        def staged = [:]
        def batches = [foreign1, foreign2, foreign3].collect { foreign ->
            def batch = porter.newBatch(folder)
            foreign.each { staged.computeIfAbsent(it, k -> new HashSet()).add(batch.addToForeign(it)) }
            return batch
        }
        def errors = new CopyOnWriteArrayList<Throwable>()

        when:
        def threads = batches.collect { batch ->
            def t = Thread.start {
                try { porter.transfer(batch) }
                catch( Throwable e ) { errors << e }
            }
            sleep(100)
            return t
        }
        threads*.join()

        then:
        errors.isEmpty()
        staged.size() == 65
        // each shared file is staged to the same target by every batch
        staged.values().every { it.size() == 1 }
        // and the batches reuse its in-flight transfer instead of submitting another
        65 * porter.createFileTransfer(_, _)
        staged.every { source, targets -> targets.every { Files.exists(it) && it.text == source.text } }

        cleanup:
        // the transfer pool is shut down by Global.cleanUp(), not by the session
        porter?.threadPool?.shutdownNow()
        session?.destroy()
        folder?.deleteDir()
    }



    static class ErrorStage extends FilePorter.FileTransfer {

        ErrorStage(Path path, Path stagePath, int maxRetries) {
            super(path, stagePath, maxRetries, new Semaphore(100))
        }

        @Override
        void run() throws Exception {
            throw new ProcessStageException('Cannot stage file')
        }
    }

    def 'should submit actions' () {

        given:
        def foreign1 = TestHelper.createInMemTempFile('hola.txt', 'hola mundo!')
        def foreign2 = TestHelper.createInMemTempFile('ciao.txt', 'ciao mondo!')

        def folder = Files.createTempDirectory('test')
        def session = new Session(workDir: folder)
        FilePorter porter = Spy(FilePorter, constructorArgs:[session])
        def files = [
                new FilePorter.FileCopy(foreign1, folder.resolve(foreign1.name)),
                new FilePorter.FileCopy(foreign2, folder.resolve(foreign2.name)) ]

        when:
        def result = porter.submitStagingActions(files)
        then:
        result.size() == 2
        result[0].result.done
        result[1].result.done
        and:
        porter.stagingTransfers.isEmpty()

        when:
        def missing = new FilePorter.FileCopy(Path.of('/missing/file'), folder.resolve('file'))
        porter.submitStagingActions(List.of(missing))
        then:
        thrown(ProcessStageException)

        cleanup:
        folder?.deleteDir()
    }



    def 'should check batch size and truth' () {
        given:
        def STAGE = Files.createTempDirectory('test')
        def FTP_FILE = 'ftp://host.com/file.txt' as Path
        def MEM_FILE = TestHelper.createInMemTempFile('bar.txt')
        def session = Mock(Session)
        session.config >> [:]
        def porter = new FilePorter(session)

        when:
        def batch = porter.newBatch(STAGE)
        then:
        !batch
        batch.size() == 0

        when:
        def result1 = batch.addToForeign(MEM_FILE)
        then:
        result1.scheme == 'file'
        batch.size() == 1
        batch

        when:
        def result2 = batch.addToForeign(FTP_FILE)
        then:
        result2.scheme == 'file'
        batch.size() == 2
        batch

        cleanup:
        STAGE?.deleteDir()

    }

    def 'should return stage path' () {

        given:
        def session = Mock(Session) { getConfig() >> [:] }
        def porter = new FilePorter(session)
        and:
        def STAGE = Files.createTempDirectory('test')
        def REMOTE_FILE1 = TestHelper.createInMemTempFile('file1.txt', 'foo')
        def REMOTE_FILE2 = TestHelper.createInMemTempFile('file2.txt', 'bar')

        when:
        def stage1 = porter.getCachePathFor(REMOTE_FILE1, STAGE)
        then:
        stage1.target.toString().startsWith( STAGE.toString() )

        when:
        def stage2 = porter.getCachePathFor(REMOTE_FILE2, STAGE)
        then:
        stage2.target.toString().startsWith( STAGE.toString() )
        stage1 != stage2

        // copy the remote files and repeat the test
        // it should return the same paths
        when:
        Files.copy(REMOTE_FILE1, stage1.target)
        Files.copy(REMOTE_FILE2, stage2.target)
        and:
        def newStage1 = porter.getCachePathFor(REMOTE_FILE1, STAGE)
        then:
        newStage1.target.toString().startsWith( STAGE.toString() )
        stage1 == newStage1
        and:
        stage1.target.exists()
        newStage1.target.exists()

        when:
        stage1.target.text = 'some other content'  // <-- modify the target file
        and:
        newStage1 = porter.getCachePathFor(REMOTE_FILE1, STAGE)
        then:
        stage1 != newStage1
        stage1.target.exists()
        !newStage1.target.exists()

        cleanup:
        STAGE?.deleteDir()
    }

    def 'should create transfer paths' () {
        given:
        def sess = Mock(Session) {
            getConfig() >> [:]
        }
        def folder = Files.createTempDirectory('test')
        def local = folder.resolve('hola.text'); local.text = 'Hola'
        and:
        def foreign = TestHelper.createInMemTempDir().resolve(local.name)

        and:
        def porter = new FilePorter(sess)

        when:
        def transfer1 = porter.createFileTransfer(local, foreign)
        then:
        transfer1.source == local
        transfer1.target == foreign

        cleanup:
        folder?.deleteDir()
    }
    def 'should stage a file' () {
        given:
        def folder = Files.createTempDirectory('test')
        def local1 = folder.resolve('hola.text')
        def foreign1 = TestHelper.createInMemTempFile('hola.txt', 'hola mundo!')
        and:
        def porter = new FilePorter.FileTransfer(foreign1, local1, 0, Mock(Semaphore))

        when:
        porter.stageForeignFile(foreign1, local1)
        then:
        local1.text == foreign1.text

        when:
        def ts = Files.getLastModifiedTime(local1)
        and:
        sleep 1100
        porter.stageForeignFile(foreign1, local1)
        then:
        // file was not touched, since it was in the cache
        ts == Files.getLastModifiedTime(local1)

        cleanup:
        folder?.deleteDir()
    }

    def 'should check recoverable stage errors' () {
        given:
        def transfer = new FilePorter.FileTransfer(Path.of('/foo'), Path.of('/bar'), 3, Mock(Semaphore))

        expect:
        transfer.recoverableError(ERROR) == EXPECTED

        where:
        ERROR                                                               | EXPECTED
        new IOException('Read data length does not match expected size')    | true
        new SocketException('Connection reset')                             | true
        new SocketTimeoutException('Read timed out')                        | true
        new NoSuchFileException('/foo')                                     | false
        new InterruptedIOException('interrupted')                           | false
    }

    def 'should retry stage on connection reset' () {
        given:
        def folder = Files.createTempDirectory('test')
        def target = folder.resolve('hola.txt')
        def source = TestHelper.createInMemTempFile('hola.txt', 'hola mundo!')
        and:
        def attempts = 0
        def transfer = Spy(new FilePorter.FileTransfer(source, target, 3, Mock(Semaphore)))

        when:
        def result = transfer.stageForeignFile(source, target)
        then:
        2 * transfer.copyForeignFile(source, target) >> {
            if( attempts++ == 0 ) throw new SocketException('Connection reset')
            Files.copy(source, target)
        }
        and:
        result == target
        target.text == 'hola mundo!'

        cleanup:
        folder?.deleteDir()
    }

    def 'should check valid files' () {
        given:
        def CONTENT = 'hola mundo!'
        def foreign1 = TestHelper.createInMemTempFile('hola.txt', CONTENT)
        and:
        def folder = Files.createTempDirectory('test')
        def local1 = folder.resolve('hola.text'); local1.text = CONTENT
        and:
        def porter = new FilePorter.FileTransfer(foreign1, local1, 0, Mock(Semaphore))

        when:
        def equals = porter.checkPathIntegrity(foreign1, local1)
        then:
        equals

        when:
        local1.text = 'foo'
        and:
        equals = porter.checkPathIntegrity(foreign1, local1)
        then:
        !equals

        cleanup:
        folder?.deleteDir()
    }

    def 'should check valid dirs' () {
        given:
        def foreign1 = TestHelper.createInMemTempDir(); foreign1.resolve('sub').mkdir()
        def f1 = foreign1.resolve('file.1'); f1.text = 'file.1'
        def f2 = foreign1.resolve('file.22'); f2.text = 'file.22'
        def f3 = foreign1.resolve('sub/file.333'); f3.text = 'file.333'
        and:
        def local1 = Files.createTempDirectory('test'); local1.resolve('sub').mkdir()
        def l1 = local1.resolve('file.1'); l1.text = 'file.1'
        def l2 = local1.resolve('file.22'); l2.text = 'file.22'
        def l3 = local1.resolve('sub/file.333'); l3.text = 'file.333'
        and:

        when:
        def equals = FilePorter.checkPathIntegrity(foreign1, local1)
        then:
        equals

        when:
        l3.text = 'foo' // <-- change the file size
        and:
        equals = FilePorter.checkPathIntegrity(foreign1, local1)
        then:
        !equals

        cleanup:
        local1?.deleteDir()
    }

    def 'should check equals and hashcode of filecopy' () {
        given:
        def copy1 = new FilePorter.FileCopy(Path.of('/some/path/foo'), Path.of('/other/path/foo'))
        def copy2 = new FilePorter.FileCopy(Path.of('/some/path/foo'), Path.of('/other/path/foo'))
        def copy3 = new FilePorter.FileCopy(Path.of('/some/path/bar'), Path.of('/other/path/bar'))
        def copy4 = new FilePorter.FileCopy(Path.of('/some/path/bar'), Path.of('/other/path/foo'))

        expect:
        copy1 == copy2
        copy1 != copy3
        copy1 != copy4
        copy3 != copy4

        and:
        copy1.hashCode() == copy2.hashCode()
        copy1.hashCode() != copy3.hashCode()
        copy1.hashCode() != copy4.hashCode()
        copy3.hashCode() != copy4.hashCode()

    }
}
