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

package nextflow.module

import java.nio.file.Files
import java.nio.file.Path

import nextflow.exception.AbortOperationException
import org.eclipse.jgit.api.Git
import spock.lang.Specification
import spock.lang.TempDir

class PipelineBundleTest extends Specification {

    @TempDir
    Path tmp

    private static Path write(Path dir, String name, String text='x') {
        final f = dir.resolve(name)
        Files.createDirectories(f.parent)
        f.text = text
        return f
    }

    private static List<String> files(Path dir) {
        PipelineBundle.files(dir).collect { it.toString() }
    }

    private static void extract(Path bundle, Path dir) {
        ModuleStorage.extractTarGz(bundle, dir, true)
    }

    def 'should bundle tracked and untracked files that Git does not ignore'() {
        given:
        write(tmp, 'main.nf')
        write(tmp, '.gitignore', 'work/\n')
        write(tmp, 'notes.txt')
        write(tmp, 'work/x')
        write(tmp, 'bin/.gitignore', '*.tmp\n')
        write(tmp, 'bin/a.tmp')
        Git.init().setDirectory(tmp.toFile()).call().withCloseable { git ->
            git.add().addFilepattern('main.nf').call()
        }

        expect:
        files(tmp) == ['.gitignore', 'bin/.gitignore', 'main.nf', 'notes.txt']
    }

    def 'should bundle tracked files that match .gitignore'() {
        given:
        write(tmp, 'main.nf')
        write(tmp, 'data/tracked.csv')
        write(tmp, 'data/deleted.csv')
        Git.init().setDirectory(tmp.toFile()).call().withCloseable { git ->
            git.add().addFilepattern('.').call()
        }
        write(tmp, '.gitignore', 'data/\n')
        Files.delete(tmp.resolve('data/deleted.csv'))
        write(tmp, 'data/new.csv')

        expect:
        files(tmp) == ['.gitignore', 'data/tracked.csv', 'main.nf']
    }

    def 'should honour the root .gitignore outside Git'() {
        given:
        write(tmp, 'main.nf')
        write(tmp, '.gitignore', 'work/\n*.log\n')
        write(tmp, 'work/a')
        write(tmp, 'x.log')

        expect:
        files(tmp) == ['.gitignore', 'main.nf']
    }

    def 'should skip installed registry modules and .module-info'() {
        given:
        write(tmp, 'main.nf')
        write(tmp, '.module-info')
        write(tmp, 'modules/nf-core/a/main.nf')
        write(tmp, 'modules/nf-core/a/.module-info')
        write(tmp, 'modules/local/b/main.nf')

        expect:
        files(tmp) == ['main.nf', 'modules/local/b/main.nf']

        when:
        Git.init().setDirectory(tmp.toFile()).call().close()

        then:
        files(tmp) == ['main.nf', 'modules/local/b/main.nf']
    }

    def 'should bundle a pipeline in a repository subdirectory'() {
        given:
        write(tmp, 'other.txt')
        write(tmp, 'pipelines/p/main.nf')
        write(tmp, 'pipelines/p/untracked.txt')
        Git.init().setDirectory(tmp.toFile()).call().close()

        expect:
        files(tmp.resolve('pipelines/p')) == ['main.nf', 'untracked.txt']
    }

    def 'should not bundle symlinks'() {
        given:
        write(tmp, 'main.nf')
        Files.createSymbolicLink(tmp.resolve('link.nf'), tmp.resolve('main.nf'))

        expect:
        files(tmp) == ['main.nf']

        when:
        Git.init().setDirectory(tmp.toFile()).call().close()

        then:
        files(tmp) == ['main.nf']
    }

    def 'should round-trip files, the executable bit and long paths'() {
        given:
        final src = tmp.resolve('src')
        final rel = 'deep/' + ('d' * 60) + '/' + ('e' * 60) + '/main.nf'
        write(src, 'main.nf', 'hello')
        write(src, 'tests/main.nf.test', 'test')
        write(src, rel, 'long')
        write(src, 'bin/run.sh').toFile().setExecutable(true)
        final bundle = tmp.resolve('p.tar.gz')

        when:
        final sum = PipelineBundle.create(src, bundle)
        extract(bundle, tmp.resolve('dst'))

        then:
        sum == 'sha256:' + ModuleStorage.computeBundleChecksum(bundle)
        tmp.resolve('dst/main.nf').text == 'hello'
        tmp.resolve('dst/tests/main.nf.test').text == 'test'
        tmp.resolve('dst').resolve(rel).text == 'long'
        Files.isExecutable(tmp.resolve('dst/bin/run.sh'))
        !Files.isExecutable(tmp.resolve('dst/main.nf'))
    }

    def 'should give the same checksum for the same tree'() {
        given:
        final src = tmp.resolve('src')
        write(src, 'main.nf')
        final a = PipelineBundle.create(src, tmp.resolve('a.tar.gz'))
        src.resolve('main.nf').toFile().setLastModified(System.currentTimeMillis() + 5000)

        expect:
        a == PipelineBundle.create(src, tmp.resolve('b.tar.gz'))
    }

    def 'should remove the partial bundle on failure'() {
        given:
        final bundle = tmp.resolve('p.tar.gz')

        when:
        PipelineBundle.create(tmp.resolve('missing'), bundle)

        then:
        thrown(AbortOperationException)
        !Files.exists(bundle)
    }
}
