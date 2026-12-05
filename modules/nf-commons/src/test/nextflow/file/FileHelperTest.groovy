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

import static java.nio.file.LinkOption.*

import java.nio.channels.SeekableByteChannel
import java.nio.file.AccessMode
import java.nio.file.CopyOption
import java.nio.file.DirectoryStream
import java.nio.file.FileAlreadyExistsException
import java.nio.file.FileStore
import java.nio.file.FileSystem
import java.nio.file.FileSystemLoopException
import java.nio.file.FileVisitOption
import java.nio.file.FileVisitResult
import java.nio.file.Files
import java.nio.file.LinkOption
import java.nio.file.NoSuchFileException
import java.nio.file.OpenOption
import java.nio.file.Path
import java.nio.file.PathMatcher
import java.nio.file.Paths
import java.nio.file.SimpleFileVisitor
import java.nio.file.StandardCopyOption
import java.nio.file.attribute.BasicFileAttributes
import java.nio.file.attribute.FileAttribute
import java.nio.file.attribute.FileAttributeView
import java.nio.file.spi.FileSystemProvider

import com.google.common.jimfs.Configuration
import com.google.common.jimfs.Jimfs
import nextflow.SysEnv
import spock.lang.Specification
import spock.lang.Unroll
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class FileHelperTest extends Specification {

    static private fs = Jimfs.newFileSystem(Configuration.unix());

    static Path createInMemTempDir() {
        Path tmp = fs.getPath("/tmp");
        tmp.mkdir()
        Files.createTempDirectory(tmp, 'test')
    }

    def 'should match invalid url prefix' (){
        expect:
        FileHelper.INVALID_URL_PREFIX.matcher(STR).matches() == EXPECTED

        where:
        EXPECTED| STR
        true    | 's3:/foo'
        true    | 'az:/foo'
        true    | 'gs:/foo'
        true    | 'xyz:/foo'
        and:
        false   | 'file:/foo'   // <- this is ok
        and:
        false   | 's3://foo'
        false   | 'az://foo'
        false   | 'gs://foo'
        false   | 'http://foo'
        false   | 'https://foo'
        false   | 'ftp://foo'
        false   | 'xyz://foo'

    }

    def 'should return a Path object' () {

        expect:
        FileHelper.asPath('file.txt') == Paths.get('file.txt')
        FileHelper.asPath('file:file.txt') == Paths.get('file:file.txt')
        FileHelper.asPath('file:/some/file.txt') == Paths.get('/some/file.txt')
        FileHelper.asPath('file:///some/file.txt') == Paths.get('/some/file.txt')
        FileHelper.asPath('file:///some/fil?.{fa,txt}') == Paths.get('/some/fil?.{fa,txt}')

        when:
        FileHelper.asPath('file://some/file.txt')
        then:
        def e = thrown(IllegalArgumentException)
        e.message == 'Malformed file URI: file://some/file.txt -- It must start either with a `file:/` or `file:///` prefix'

        when:
        FileHelper.asPath('')
        then:
        e = thrown(IllegalArgumentException)
        e.message == 'Path string cannot be empty'

        when:
        FileHelper.asPath('\n/some/file.txt')
        then:
        e = thrown(IllegalArgumentException)
        e.message == "Path string cannot start with a blank or special characters -- Offending path: '\\n/some/file.txt'"

        when:
        FileHelper.asPath('/some/file.txt\n')
        then:
        e = thrown(IllegalArgumentException)
        e.message == "Path string cannot ends with a blank or special characters -- Offending path: '/some/file.txt\\n'"

        when:
        FileHelper.asPath('s3:/some/broken/url')
        then:
        e = thrown(IllegalArgumentException)
        e.message == "File path is prefixed with an invalid URL scheme - Offending path: 's3:/some/broken/url'"
    }

    def 'should strip query params from http files' () {
        when:
        def path = FileHelper.asPath('http://host.com/some/path/file.txt?x=1')
        then:
        path.toString() == '/some/path/file.txt'
        path.getFileName().toString() == 'file.txt'
        path.toUri() == new URI('http://host.com/some/path/file.txt?x=1')
    }

    @Unroll
    def 'should remove consecutive slashes in the path' () {
        expect:
        FileHelper.asPath(STR).toUri() == EXPECTED
        where:
        STR                         | EXPECTED
        'http://foo//this///that'   | new URI('http://foo/this/that')
        'http://foo/this//that?x'   | new URI('http://foo/this/that?x')
        'http://foo/this//that?x//' | new URI('http://foo/this/that?x//') // <-- ignore slashes in the params
    }

    def 'should create a valid uri' () {

        def URI uri

        when:
        uri = FileHelper.toPathURI('jimfs:test/some/file')
        then:
        uri == new URI('jimfs:test/some/file')
        uri.scheme == 'jimfs'
        uri.path == null        // note: path is null because it is not a valid hierarchical URI. See http://docs.oracle.com/javase/7/docs/api/java/net/URI.html

        when:
        uri = FileHelper.toPathURI('/a/b/c')
        then:
        uri == new URI('/a/b/c')
        uri.path == '/a/b/c'
        uri.authority == null

        when:
        uri = FileHelper.toPathURI('a/b/c')
        then:
        uri == new URI('a/b/c')
        uri.path == 'a/b/c'
        uri.authority == null

        when:
        uri = FileHelper.toPathURI('//xxx/a/b/c')
        then:
        uri == new URI('//xxx/a/b/c')
        uri.authority == 'xxx'
        uri.path == '/a/b/c'

        when:
        uri = FileHelper.toPathURI('file:/a/b/c')
        then:
        uri == new URI('file:/a/b/c')
        uri.path == '/a/b/c'
        uri.scheme == 'file'

        when:
        uri = FileHelper.toPathURI('file://a/b/c')
        then:
        uri == new URI('file://a/b/c')
        uri.path == '/b/c'
        uri.scheme == 'file'
        uri.authority == 'a'

        when:
        uri = FileHelper.toPathURI('file:///a/b/c')
        then:
        uri == new URI('file:///a/b/c')
        uri.path == '/a/b/c'
        uri.scheme == 'file'

        when:
        uri = FileHelper.toPathURI('file:///a/b/c{1,2}')
        then:
        uri.path == '/a/b/c{1,2}'
        uri.scheme == 'file'

        when:
        uri = FileHelper.toPathURI('dx://grape:/data/ggal/ggal_test_1.fq')
        then:
        uri == new URI('dx://grape:/data/ggal/ggal_test_1.fq')
        uri.scheme == 'dx'
        uri.path == '/data/ggal/ggal_test_1.fq'
        uri.authority == 'grape:'

        when:
        uri = FileHelper.toPathURI('dx://grape:/data/ggal/ggal_test_?.fq')
        then:
        uri == new URI('dx://grape:/data/ggal/ggal_test_%3F.fq')
        uri.scheme == 'dx'
        uri.path == '/data/ggal/ggal_test_?.fq'
        uri.authority == 'grape:'

        when:
        uri = FileHelper.toPathURI('file:///some/file.txt#abc')
        then:
        uri.scheme == 'file'
        uri.path == '/some/file.txt#abc'

        when:
        uri = FileHelper.toPathURI('igfs:///work/dir')
        then:
        uri.scheme == 'igfs'
        uri.path == '/work/dir'

        when:
        uri = FileHelper.toPathURI('igfs://work/dir')
        then:
        uri.scheme == 'igfs'
        uri.path == '/work/dir'

    }


    def 'test normalize' () {

        expect:
        FileHelper.normalizePath( 'file.name' ) == 'file.name'
        FileHelper.normalizePath( '~file.name' ) == '~file.name'
        FileHelper.normalizePath( '~' ) == System.properties['user.home']
        FileHelper.normalizePath( '~/path/file.name' ) == System.properties['user.home'] + '/path/file.name'

    }

    def 'should strip current-dir segments' () {
        expect:
        FileHelper.stripCurrentDirSegments(PATH) == EXPECTED

        where:
        PATH                         | EXPECTED
        null                         | null
        ''                           | ''
        'results/x.vcf.gz'           | 'results/x.vcf.gz'
        './results/x.vcf.gz'         | 'results/x.vcf.gz'
        '././x.txt'                  | 'x.txt'
        'a/./b/./c.txt'              | 'a/b/c.txt'
        './/x.txt'                   | 'x.txt'
        './/./x.txt'                 | 'x.txt'
        'a//b/.//c.txt'              | 'a/b/c.txt'
        './/'                        | './'
        './*.vcf'                    | '*.vcf'
        '.hidden'                    | '.hidden'
        '../x.txt'                   | '../x.txt'
        '.'                          | '.'
        './'                         | './'
        '/abs/./x.txt'               | '/abs/./x.txt'
    }

    def 'test isEmpty file'() {

        setup:
        def emptyFile = File.createTempFile('test','test')
        def notEmptyFile = File.createTempFile('test','test')
        notEmptyFile.text = 'HOLA'
        emptyFile.deleteOnExit()
        notEmptyFile.deleteOnExit()

        expect:
        FileHelper.empty(emptyFile)
        !FileHelper.empty(notEmptyFile)

    }

    def 'test isEmpty dir'() {

        setup:
        def emptyDir = File.createTempDir()
        def notEmptyDir = File.createTempDir()
        File.createTempFile('test','test', notEmptyDir)

        expect:
        FileHelper.empty(emptyDir)
        !FileHelper.empty(notEmptyDir)

        cleanup:
        emptyDir.deleteDir()
        notEmptyDir.deleteDir()

    }


    def 'test empty file' () {

        setup:
        def fileEmpty = File.createTempFile('test','test')
        fileEmpty.deleteOnExit()

        File folderEmpty = File.createTempDir()

        File  folderNotEmpty = File.createTempDir()
        def fileInFolder = new File(folderNotEmpty, 'filename')
        fileInFolder.createNewFile()

        def fileNotEmpty = File.createTempFile('test','test')
        fileNotEmpty.text = 'Hola'
        fileNotEmpty.deleteOnExit()

        expect:
        FileHelper.empty(new File('non existing'))
        FileHelper.empty(fileEmpty)
        !FileHelper.empty(fileNotEmpty)
        FileHelper.empty(folderEmpty)
        !FileHelper.empty(folderNotEmpty)

        cleanup:
        fileEmpty.delete()
        folderNotEmpty?.deleteDir()
        folderEmpty?.deleteDir()

    }

    def 'test empty path' () {

        given:
        Path baseFolder = Files.createTempDirectory('empty')

        Path fileEmpty = Files.createTempFile(baseFolder, 'test','txt')
        Path folderEmpty = Files.createTempDirectory(baseFolder, null)
        Path folderNotEmpty = Files.createTempDirectory(baseFolder, null)
        Path fileInFolder = folderNotEmpty.resolve( 'empty_file' )
        Files.createFile(fileInFolder)

        Path fileNotEmpty = folderNotEmpty.resolve('not_empty_file')
        fileNotEmpty.text = 'Hola'

        Path fileNotExist = Paths.get('not_existing_file')

        expect:
        FileHelper.empty(fileNotExist)
        FileHelper.empty(fileEmpty)
        !FileHelper.empty(fileNotEmpty)
        FileHelper.empty(folderEmpty)
        !FileHelper.empty(folderNotEmpty)

        cleanup:
        baseFolder?.deleteDir()

    }

    def 'test nameParts' () {

        expect:
        FileHelper.nameParts("hola") == ['hola',0]
        FileHelper.nameParts("hola123")  == ['hola',123]
        FileHelper.nameParts("hola1")  == ['hola',1]
        FileHelper.nameParts("x")  == ['x',0 ]
        FileHelper.nameParts("x1")  == ['x',1 ]
        FileHelper.nameParts("1")  == ['',1]

    }

    def 'tests parent' () {

        expect:
        new File(".") .parentFile == null
        new File("hola") .parentFile == null
        new File("/").parentFile == null
        new File("/").absoluteFile == new File("/")
        new File('.').absolutePath.startsWith('/')
    }


    def 'cached path'() {

        given:
        final localCacheDir = Files.createTempDirectory('cache')
        final testFolder = Files.createTempDirectory('test')
        final file1 = testFolder.resolve('file1.txt')
        final file2 = testFolder.resolve('file2.txt')
        file1.text = 'File 1'
        file2.text = 'File 2'

        // create a sub-dir with two files
        final dir1 = testFolder.resolve('dir1')
        dir1.mkdir()
        final file3 = dir1.resolve('file3')
        final file4 = dir1.resolve('file4')
        file3.text = 'File 3'
        file4.text = 'File 4'

        final id = UUID.randomUUID()

        when:
        def cache1 = FileHelper.getLocalCachePath(file1, localCacheDir, id)
        then:
        cache1 != file1
        cache1.text == file1.text
        cache1.getFileName() == file1.getFileName()
        cache1.parent.parent.parent == localCacheDir

        when:
        def cache2 = FileHelper.getLocalCachePath(file2, localCacheDir, id)
        then:
        cache2 != cache1
        cache2 != file2
        cache2.text == file2.text
        cache2.getFileName() == file2.getFileName()
        cache2.parent.parent.parent == localCacheDir

        when:
        def cache3 = FileHelper.getLocalCachePath(file1, localCacheDir, id)
        then:
        cache3 == cache1
        cache3 != file1
        cache3.text == file1.text

        when:
        def cache4 = FileHelper.getLocalCachePath(dir1, localCacheDir, id)
        then:
        Files.isDirectory(cache4)
        cache4 != dir1
        cache4.getName() == dir1.getName()
        cache4.resolve('file3').text == file3.text
        cache4.resolve('file4').text == file4.text

        cleanup:
        testFolder?.deleteDir()
        localCacheDir?.deleteDir()
    }


    def 'visit files'() {

        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('file1.txt').text = 'file 1'
        folder.resolve('file2.fa').text = 'file 2'
        Files.createSymbolicLink(folder.resolve('link_file2.fa'), folder.resolve('file2.fa'))
        folder.resolve('dir1').mkdir()
        folder.resolve('dir1').resolve('file_3.txt').text = 'file 3'
        folder.resolve('dir1').resolve('file_4.txt').text = 'file 4'
        folder.resolve('dir1').resolve('dir2').mkdir()

        when:
        def result = []
        FileHelper.visitFiles(folder, 'file1.txt', relative: true) { result << it.toString() }
        then:
        result == ['file1.txt']

        when:
        result = []
        FileHelper.visitFiles(folder, 'file*', relative: true) { result << it.toString() }
        then:
        result.sort() == ['file1.txt', 'file2.fa']

        when:
        result = []
        FileHelper.visitFiles(folder, 'dir1/dir2', relative: true) { result << it.toString() }
        then:
        result.sort() == ['dir1/dir2']

        when:
        result = []
        FileHelper.visitFiles(folder, '**/file_*', relative: true) { result << it.toString() }
        then:
        result.sort() == ['dir1/file_3.txt', 'dir1/file_4.txt']

        when:
        result = []
        FileHelper.visitFiles(folder, '*.fa', relative: true) { result << it.toString() }
        then:
        result.sort() == ['file2.fa', 'link_file2.fa']

        cleanup:
        folder?.deleteDir()

    }

    def 'visit files 2'() {

        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('file1.txt').text = 'file 1'
        folder.resolve('file2.fa').text = 'file 2'
        folder.resolve('dir1').mkdir()
        folder.resolve('dir1').resolve('file3.txt').text = 'file 3'
        folder.resolve('dir1').resolve('dir2').mkdirs()
        folder.resolve('dir1').resolve('dir2').resolve('file4.fa').text = 'file '
        Files.createSymbolicLink( folder.resolve('dir_link'), folder.resolve('dir1') )

        when:
        def result = []
        FileHelper.visitFiles(folder, '**.fa', relative: true) { result << it.toString() }
        then:
        result.sort() == ['dir1/dir2/file4.fa', 'dir_link/dir2/file4.fa', 'file2.fa']

        when:
        result = []
        FileHelper.visitFiles(folder, '**.fa', relative: true, followLinks: false) { result << it.toString() }
        then:
        result.sort() == ['dir1/dir2/file4.fa', 'file2.fa']

        when:
        result = []
        FileHelper.visitFiles(folder, '**.fa', relative: true, maxDepth: 1) { result << it.toString() }
        then:
        result.sort() == ['file2.fa']

        cleanup:
        folder?.deleteDir()
    }

    def 'visit files 3' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        folder.resolve('file1.txt').text = 'file 1'
        folder.resolve('file2.fa').text = 'file 2'
        folder.resolve('file3.bam').text = 'file 2'
        Files.createSymbolicLink(
                folder.resolve('file4.fa'),
                folder.resolve('file3.bam'))
        and:
        folder.resolve('subdir_real').mkdirs()
        folder.resolve('subdir_real/file5.fa').text = 'file 5'
        and:
        Files.createSymbolicLink(
                folder.resolve('subdir_link'),
                folder.resolve('subdir_real'))

        when:
        def result = []
        FileHelper.visitFiles(folder, '**.fa', relative: true) { result << it.toString() }
        then:
        result.sort() == ['file2.fa','file4.fa','subdir_link/file5.fa', 'subdir_real/file5.fa']

        when:
        result = []
        FileHelper.visitFiles(folder, '**.fa', relative: true, followLinks: false) { result << it.toString() }
        then:
        // note: "file4.fa" is included in the result because it matches the name of the symlink file
        result.sort() == ['file2.fa','file4.fa','subdir_real/file5.fa']

        cleanup:
        folder?.deleteDir()
    }

    def 'visit files in a base path with glob characters' () {
        given:
        def folder = Files.createTempDirectory('test[a-b]')
        folder.resolve('file1.txt').text = 'file 1'
        folder.resolve('file2.fa').text = 'file 2'

        when:
        def result = []
        FileHelper.visitFiles(folder, 'file*', relative: true) { result << it.toString() }
        then:
        result.sort() == ['file1.txt', 'file2.fa']

        cleanup:
        folder.deleteDir()
    }

    def 'match files containing glob characters' () {
        given:
        def folder = Files.createTempDirectory('test[a-b]')
        folder.resolve('file*.txt').text = 'file 1'
        folder.resolve('file?.fa').text = 'file 2'
        folder.resolve('file{a,b}.fa').text = 'file 3'
        folder.resolve('file[a-b].fa').text = 'file 4'

        when:
        def result = []
        FileHelper.visitFiles(folder, 'x*', relative: true) { result << it.toString() }
        then:
        result.sort() == []

        when:
        result = []
        FileHelper.visitFiles(folder, 'file\\*.txt', relative: true) { result << it.toString() }
        then:
        result.sort() == ['file*.txt']

        when:
        result = []
        FileHelper.visitFiles(folder, 'file\\?.fa', relative: true) { result << it.toString() }
        then:
        result.sort() == ['file?.fa']

        when:
        result = []
        FileHelper.visitFiles(folder, 'file\\{a,b\\}.fa', relative: true) { result << it.toString() }
        then:
        result.sort() == ['file{a,b}.fa']

        when:
        result = []
        FileHelper.visitFiles(folder, 'file\\[a-b\\].fa', relative: true) { result << it.toString() }
        then:
        result.sort() == ['file[a-b].fa']

        when:
        result = []
        FileHelper.visitFiles(folder, 'file*.fa', relative: true) { result << it.toString() }
        then:
        result.sort() == ['file?.fa','file[a-b].fa','file{a,b}.fa']

        when:
        result = []
        FileHelper.visitFiles(folder, 'file\\[*\\].fa', relative: true) { result << it.toString() }
        then:
        result.sort() == [ 'file[a-b].fa' ]


        cleanup:
        folder.deleteDir()
    }

    def 'should not visit files inside a hidden directory' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        folder.resolve('sub/outs').mkdirs()
        folder.resolve('sub/outs/keep.txt').text = 'keep me'
        and:
        // a file whose own name is *not* dot-prefixed, but that lives inside a hidden directory
        // e.g. the metadata files created by Fusion under `<workDir>/.fusion/v1/...`
        folder.resolve('.fusion/v1/sub/outs').mkdirs()
        folder.resolve('.fusion/v1/sub/outs/md.json').text = 'fusion internal'

        when: 'hidden files are excluded by default'
        def result = []
        FileHelper.visitFiles(folder, '**/outs/**', type: 'file', relative: true) { result << it.toString() }
        then:
        result.sort() == ['sub/outs/keep.txt']

        when: 'hidden files are explicitly requested'
        result = []
        FileHelper.visitFiles(folder, '**/outs/**', type: 'file', relative: true, hidden: true) { result << it.toString() }
        then:
        result.sort() == ['.fusion/v1/sub/outs/md.json', 'sub/outs/keep.txt']

        cleanup:
        folder?.deleteDir()
    }

    def 'should visit files inside a hidden directory named by the pattern' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        folder.resolve('.fusion/v1/.nested').mkdirs()
        folder.resolve('.fusion/v1/md.json').text = 'fusion internal'
        // these are hidden in a position the pattern does not authorise
        folder.resolve('.fusion/v1/.nested/deep.json').text = 'nested hidden dir'
        folder.resolve('.fusion/.dotfile').text = 'nested hidden file'
        and:
        folder.resolve('sub/.hidden').mkdirs()
        folder.resolve('sub/.hidden/data.txt').text = 'data'

        when: 'the hidden component is the first one'
        def result = []
        FileHelper.visitFiles(folder, '.fusion/**', type: 'file', relative: true) { result << it.toString() }
        then:
        // note: a pattern naming a hidden component includes any hidden path, unlike bash
        // that would only return `.fusion/v1/md.json`
        result.sort() == ['.fusion/.dotfile', '.fusion/v1/.nested/deep.json', '.fusion/v1/md.json']

        when: 'the hidden component is *not* the first one'
        result = []
        FileHelper.visitFiles(folder, 'sub/.hidden/*', type: 'file', relative: true) { result << it.toString() }
        then:
        result.sort() == ['sub/.hidden/data.txt']

        cleanup:
        folder?.deleteDir()
    }

    def 'should not visit a hidden file in a visible directory' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        folder.resolve('sub').mkdirs()
        folder.resolve('sub/file.txt').text = 'visible'
        folder.resolve('sub/.secret.txt').text = 'hidden'

        when:
        def result = []
        FileHelper.visitFiles(folder, '**', type: 'file', relative: true) { result << it.toString() }
        then:
        result.sort() == ['sub/file.txt']

        when:
        result = []
        FileHelper.visitFiles(folder, '**', type: 'file', relative: true, hidden: true) { result << it.toString() }
        then:
        result.sort() == ['sub/.secret.txt', 'sub/file.txt']

        cleanup:
        folder?.deleteDir()
    }

    def 'should visit files when the start folder is itself hidden' () {
        given:
        // mimic a task work directory nested under a dot-directory e.g. /scratch/.tmp/ab/cdef
        def root = Files.createTempDirectory('test')
        def folder = root.resolve('.tmp/ab/cdef')
        folder.mkdirs()
        and:
        folder.resolve('outs').mkdirs()
        folder.resolve('outs/keep.txt').text = 'keep me'
        folder.resolve('.fusion/v1/outs').mkdirs()
        folder.resolve('.fusion/v1/outs/md.json').text = 'fusion internal'

        when:
        def result = []
        FileHelper.visitFiles(folder, 'outs/**', type: 'file', relative: true) { result << it.toString() }
        then:
        result.sort() == ['outs/keep.txt']

        cleanup:
        root?.deleteDir()
    }

    def 'should keep the legacy behaviour when using regex syntax' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        folder.resolve('rx/.hid').mkdirs()
        folder.resolve('rx/.hid/keep.json').text = 'keep me'

        when: 'a regex pattern is used, hidden directories are not pruned'
        def result = []
        FileHelper.visitFiles(folder, /rx\/\.hid\/keep\.json/, syntax: 'regex', type: 'file', relative: true) { result << it.toString() }
        then:
        result == ['rx/.hid/keep.json']

        cleanup:
        folder?.deleteDir()
    }

    @Unroll
    def 'should check hidden component for #PATTERN' () {
        expect:
        FileHelper.hasHiddenComponent(PATTERN) == EXPECTED

        where:
        PATTERN             | EXPECTED
        null                | false
        ''                  | false
        '*'                 | false
        '**'                | false
        'foo/**'            | false
        'foo.txt'           | false
        '*.txt'             | false
        '.'                 | false
        '..'                | false
        '../foo'            | false
        './foo'             | false
        'foo/./bar'         | false
        'foo/../bar'        | false
        '.git'              | true
        '..foo'             | true
        '.git/config'       | true
        './.git/config'     | true
        '*/.git/config'     | true
        '**/.*/outs/*'      | true
        '\\.git/config'     | true
        '{.foo,bar}/*'      | true
        '*/{bar,.foo}/*'    | true
    }

    @Unroll
    def 'should apply the dot rule as bash does for #PATTERN' () {
        given:
        // expected values verified against bash 5.3, zsh 5.9 and CPython glob
        def folder = Files.createTempDirectory('test')
        folder.resolve('.foo').mkdirs()
        folder.resolve('pub').mkdirs()
        folder.resolve('.foo/bar.txt').text = 'hidden dir'
        folder.resolve('.secret.txt').text = 'hidden file'
        folder.resolve('pub/bar.txt').text = 'visible dir'
        folder.resolve('visible.txt').text = 'visible file'

        when:
        def result = []
        FileHelper.visitFiles(folder, PATTERN, type: 'file', relative: true) { result << it.toString() }
        then:
        result.sort() == EXPECTED

        cleanup:
        folder?.deleteDir()

        where:
        PATTERN      | EXPECTED
        '*.txt'      | ['visible.txt']
        '*/bar.txt'  | ['pub/bar.txt']
        '.*/bar.txt' | ['.foo/bar.txt']
    }

    @Unroll
    def 'should authorise a hidden directory named by the pattern for #PATTERN' () {
        given:
        // expected values verified against bash 5.3 and zsh 5.9
        // note: the hidden dirs are nested below `sub` because the Java glob `**` does not
        // match zero directories, unlike the bash and zsh one
        def folder = Files.createTempDirectory('test')
        folder.resolve('sub/.hiddenmid/outs').mkdirs()
        folder.resolve('sub/.other/outs').mkdirs()
        folder.resolve('sub/vis/outs').mkdirs()
        folder.resolve('sub/.hiddenmid/outs/b.txt').text = 'b'
        folder.resolve('sub/.other/outs/d.txt').text = 'd'
        folder.resolve('sub/vis/outs/c.txt').text = 'c'

        when:
        def result = []
        FileHelper.visitFiles(folder, PATTERN, type: 'file', relative: true) { result << it.toString() }
        then:
        result.sort() == EXPECTED

        cleanup:
        folder?.deleteDir()

        where:
        PATTERN                 | EXPECTED
        // a literal dotted component authorises only that name
        '**/.hiddenmid/outs/*'  | ['sub/.hiddenmid/outs/b.txt']
        // a dotted glob component authorises any hidden name
        '**/.*/outs/*'          | ['sub/.hiddenmid/outs/b.txt', 'sub/.other/outs/d.txt']
        // a dotted brace alternative names the hidden dir as well
        '**/{.hiddenmid,vis}/outs/*' | ['sub/.hiddenmid/outs/b.txt', 'sub/vis/outs/c.txt']
        // no dotted component, all hidden dirs are pruned -- this is the issue #7480 case
        '**/outs/**'            | ['sub/vis/outs/c.txt']
    }

    def 'get max depth'() {
        expect:
        FileHelper.getMaxDepth(1,null) == 1
        FileHelper.getMaxDepth(10,null) == 10
        FileHelper.getMaxDepth(0,'**') == 0
        FileHelper.getMaxDepth(1,'**') == 1
        FileHelper.getMaxDepth(null,null) == 0
        FileHelper.getMaxDepth(null,'abc') == 0
        FileHelper.getMaxDepth(null,'a/b') == 1
        FileHelper.getMaxDepth(null,'a/b/c') == 2
        FileHelper.getMaxDepth(null,'a/b/c/d') == 3
        FileHelper.getMaxDepth(null,'/a/b/c/d') == 3
        FileHelper.getMaxDepth(null,'a/**') == Integer.MAX_VALUE
    }

    @Unroll
    def 'should build prefix matchers for #SYNTAX:#PATTERN' () {
        expect:
        FileHelper.getPrefixMatchers(SYNTAX, PATTERN, Paths.get('/work/ab/cdef'))?.size() == EXPECTED

        where:
        SYNTAX  | PATTERN                              | EXPECTED
        'glob'  | 'a/b'                                | 1
        'glob'  | 'out-busco/*/run_*/full_table.tsv'   | 3
        'glob'  | 'dir?/sub[a-z]/file.txt'             | 2
        'glob'  | '.hidden/sub/*'                      | 2
        'regex' | 'a/b'                                | null
        'glob'  | '*.txt'                              | null
        'glob'  | 'a/**/b'                             | null
        'glob'  | '{a,b}/c'                            | null
        'glob'  | 'a\\/b'                              | null
        'glob'  | '/a/b'                               | null
        'glob'  | 'a/b/'                               | null
        'glob'  | 'a//b'                               | null
        'glob'  | './a/b'                              | null
        'glob'  | 'a/../b'                             | null
    }

    def 'should disable prefix pruning for relative folders and non-unix file systems' () {
        given:
        def unixFs = Jimfs.newFileSystem(Configuration.unix())
        def winFs = Jimfs.newFileSystem(Configuration.windows())
        Files.createDirectories(unixFs.getPath('/work/rel/sub'))
        Files.writeString(unixFs.getPath('/work/rel/sub/a.txt'), 'ok')
        def relFolder = unixFs.getPath('rel')

        when:
        def result = []
        FileHelper.visitFiles(relFolder, 'rel/sub/*.txt') { result << it.toString() }

        then:
        FileHelper.getPrefixMatchers('glob', 'a/b', relFolder) == null
        FileHelper.getPrefixMatchers('glob', 'a/b', winFs.getPath('C:\\work')) == null
        result == ['rel/sub/a.txt']

        cleanup:
        unixFs?.close()
        winFs?.close()
    }

    @Unroll
    def 'should prune non-matching subdirectories during visitFiles (#LABEL)' () {
        given:
        def backingFs = Jimfs.newFileSystem(Configuration.unix())
        def trackingFs = new TrackingFileSystem(backingFs, THROW_MATCHER, TRAILING_SLASH)
        def workDir = trackingFs.getPath('/work')
        ['out-busco/x/run_y/full_table.tsv', 'out-busco/x/other/skip.tsv',
         'lineages/lin1/hmms/f1.hmm', 'unrelated/a/b/c.tsv'].each { String rel ->
            def p = backingFs.getPath('/work').resolve(rel)
            Files.createDirectories(p.parent)
            Files.writeString(p, rel)
        }

        when: 'walking a deep wildcard glob'
        def result = []
        FileHelper.visitFiles(workDir, 'out-busco/*/run_*/full_table.tsv', relative: true) { result << it.toString() }
        then:
        result == ['out-busco/x/run_y/full_table.tsv']
        trackingFs.listedDirs == ['/work', '/work/out-busco', '/work/out-busco/x', '/work/out-busco/x/run_y'] as Set

        when: 'matching directories with an oversized user maxDepth'
        trackingFs.listedDirs.clear()
        result = []
        FileHelper.visitFiles(workDir, 'out-busco/*/run_*', type: 'dir', maxDepth: 10, relative: true) { result << it.toString() }
        then:
        result == ['out-busco/x/run_y']
        trackingFs.listedDirs == ['/work', '/work/out-busco', '/work/out-busco/x'] as Set

        cleanup:
        backingFs?.close()

        where:
        LABEL                           | THROW_MATCHER | TRAILING_SLASH
        'native PathMatcher'            | false         | false
        'fallback matcher + trailing /' | true          | true
    }

    @Unroll
    def 'should match unpruned walk across patterns and options on #FS_LABEL' () {
        given:
        def holder = createDiffTree(FS_KIND)
        Path folder = holder.folder as Path
        def patterns = [
            'out-busco/*/run_*/full_table.tsv',
            'out-busco/?/run_?/full_table.tsv',
            'out-busco/*/run_*',
            'dir[12]/*.txt',
            'dir[!1]/*.txt',
            'dir[.-0]/*.txt',
            'dir1/*/*.txt',
            '.hidden/sub/*',
            'out-busco/.*/run_*/*',
            'out-busco/*/.run_*/*',
            '*.txt',
            '**/full_table.tsv',
            '{out-busco,dir1}/*/*',
            'dir\\[x\\]/*',
        ]
        def optionSets = [
            [relative: true],
            [type: 'file', relative: true],
            [type: 'dir', relative: true],
            [followLinks: false, relative: true],
            [type: 'dir', followLinks: false, relative: true],
            [hidden: true, relative: true],
            [maxDepth: 0, relative: true],
            [maxDepth: 1, relative: true],
            [maxDepth: 2, relative: true],
            [maxDepth: 10, relative: true],
            [type: 'dir', maxDepth: 10, relative: true],
            [type: 'dir', relative: false],
        ]

        when:
        int nonEmptyCases = 0
        def mismatches = []
        for( String pattern : patterns ) {
            for( Map opts : optionSets ) {
                def actual = []
                FileHelper.visitFiles(opts, folder, pattern) { Path p -> actual << p.toString() }
                def expected = visitFilesUnpruned(opts, folder, pattern)
                if( expected ) nonEmptyCases++
                if( actual.sort() != expected.sort() )
                    mismatches << "pattern='$pattern' opts=$opts -> actual=$actual expected=$expected"
            }
        }
        def regexOpts = [syntax: 'regex', type: 'file', relative: true]
        def actualRx = []
        FileHelper.visitFiles(regexOpts, folder, /out-busco\/[^\/]+\/run_[^\/]+\/full_table\.tsv/) { Path p -> actualRx << p.toString() }
        if( actualRx.sort() != visitFilesUnpruned(regexOpts, folder, /out-busco\/[^\/]+\/run_[^\/]+\/full_table\.tsv/).sort() )
            mismatches << "regex mismatch -> actual=$actualRx"

        then:
        mismatches == []
        nonEmptyCases > 40

        cleanup:
        (holder.cleanup as Closure)?.call()

        where:
        FS_LABEL                        | FS_KIND
        'default filesystem'            | 'default'
        'Jimfs (non-default FS)'        | 'jimfs'
        'remote-like fallback+slash FS' | 'remote'
    }

    private static Map createDiffTree(String kind) {
        def jfs = kind == 'default' ? null : Jimfs.newFileSystem(Configuration.unix())
        Path backing = kind == 'default' ? Files.createTempDirectory('nf-diff-walk-') : Files.createDirectories(jfs.getPath('/work'))
        Path folder = kind == 'remote' ? new TrackingFileSystem(jfs, true, true).getPath('/work') : backing

        ['out-busco/x/run_y/full_table.tsv', 'out-busco/x/run_y/.dot.tsv', 'out-busco/x/run_y/sub/deep.tsv',
         'out-busco/x/nope/full_table.tsv', 'out-busco/x/.run_h/full_table.tsv', 'out-busco/.hid/run_y/full_table.tsv',
         'out-busco/ab/run_1/full_table.tsv', 'lineages/lin1/hmms/f1.hmm',
         'dir1/a.txt', 'dir2/b.txt', 'dir./d.txt', 'dir0/e.txt', 'dir[x]/g.txt',
         '.hidden/sub/file.txt', 'root.txt', '.root_hidden.txt'].each { String rel ->
            def target = backing.resolve(rel)
            Files.createDirectories(target.parent)
            Files.writeString(target, rel)
        }
        Files.createSymbolicLink(backing.resolve('lineages_link'), backing.resolve('lineages'))
        Files.createSymbolicLink(backing.resolve('out-busco/x/run_y/link_table.tsv'), backing.resolve('out-busco/x/run_y/full_table.tsv'))
        Files.createSymbolicLink(backing.resolve('dir1/dir_link'), backing.resolve('dir2'))

        return [folder: folder, cleanup: { jfs ? jfs.close() : backing.deleteDir() }]
    }

    // frozen pre-#8132 visitFiles reference used by the differential walk test
    private static List<String> visitFilesUnpruned(Map options, Path folder, String filePattern) {
        final type = options.type ?: 'any'
        final walkOptions = options.followLinks == false ? EnumSet.noneOf(FileVisitOption.class) : EnumSet.of(FileVisitOption.FOLLOW_LINKS)
        final int maxDepth = FileHelper.getMaxDepth(options.maxDepth, filePattern)
        final syntax = options.syntax ?: 'glob'
        final isGlob = syntax == 'glob'
        final includeHidden = options.hidden as Boolean ?: (isGlob ? FileHelper.hasHiddenComponent(filePattern) : filePattern.startsWith('.'))
        final includeDir = type in ['dir','any']
        final includeFile = type in ['file','any']
        final relative = options.relative == true
        final matcher = FileHelper.getPathMatcherFor("$syntax:${filePattern}", folder.fileSystem)
        final result = []

        Files.walkFileTree(folder, walkOptions, Integer.MAX_VALUE, new SimpleFileVisitor<Path>() {
            @Override
            FileVisitResult preVisitDirectory(Path fullPath, BasicFileAttributes attrs) throws IOException {
                final int depth = fullPath.nameCount - folder.nameCount
                final path = FileHelper.relativize0(folder, fullPath)
                final hidden = fullPath.getFileName()?.toString()?.startsWith('.')
                if( depth>0 && isGlob && !includeHidden && hidden )
                    return FileVisitResult.SKIP_SUBTREE
                if( depth>0 && includeDir && matcher.matches(path) && attrs.isDirectory() && (includeHidden || !hidden) )
                    result << (relative ? path : FileHelper.stripTrailingSlash(fullPath)).toString()
                return depth > maxDepth ? FileVisitResult.SKIP_SUBTREE : FileVisitResult.CONTINUE
            }

            @Override
            FileVisitResult visitFile(Path fullPath, BasicFileAttributes attrs) throws IOException {
                final path = fullPath.isAbsolute() ? folder.relativize(fullPath) : fullPath
                final hidden = fullPath.getFileName()?.toString()?.startsWith('.')
                if( includeFile && matcher.matches(path) && (attrs.isRegularFile() || (options.followLinks == false && attrs.isSymbolicLink())) && (includeHidden || !hidden) )
                    result << (relative ? path : fullPath).toString()
                return FileVisitResult.CONTINUE
            }
        })
        return result
    }


    def 'no such file'() {

        when:
        FileHelper.visitFiles(Paths.get('/some/missing/path'),'*', { return it })
        then:
        thrown(NoSuchFileException)

    }


    def 'should copy file path to foreign file system' () {

        given:
        def target = createInMemTempDir()
        def source = Files.createTempDirectory('test')
        def file = source.resolve('file.txt')
        def copy = target.resolve('copy.txt')
        file.text = 'Hello world'

        when:
        FileHelper.copyPath(file, copy)
        then:
        copy.text == 'Hello world'
        file.exists()

        when:
        FileHelper.copyPath(file, copy)
        then:
        thrown(FileAlreadyExistsException)

        when:
        file.text = 'Hi there'
        FileHelper.copyPath(file, copy, StandardCopyOption.REPLACE_EXISTING)
        then:
        copy.text == 'Hi there'
        file.exists()

        cleanup:
        source.deleteDir()

    }

    def 'should copy dir path to foreign file system' () {

        given:
        def root = Files.createTempDirectory('test')
        def source = root.resolve('source')
        def target = createInMemTempDir().resolve('copy')

        new FileTreeBuilder(root.toFile())
                .dir('source') {
                    file('file_1','alpha')
                    file('file_2','beta')
                    dir('dir1')  {
                        file('file_3', 'delta')
                    }
                    dir('dir2') {
                        file('file_4', 'gamma')
                        dir('dir3') {
                            file('file_5', 'omega')
                        }
                    }
                }

        when:
        FileHelper.copyPath(source, target)
        then:
        target.isDirectory()
        target.resolve('file_1').text == 'alpha'
        target.resolve('file_2').text == 'beta'
        target.resolve('dir1/file_3').text == 'delta'
        target.resolve('dir2/file_4').text == 'gamma'
        target.resolve('dir2/dir3/file_5').text == 'omega'
        source.exists()

        when:
        target = root.resolve('copy')
        FileHelper.copyPath(source, target)
        then:
        target.isDirectory()
        target.resolve('file_1').text == 'alpha'
        target.resolve('file_2').text == 'beta'
        target.resolve('dir1/file_3').text == 'delta'
        target.resolve('dir2/file_4').text == 'gamma'
        target.resolve('dir2/dir3/file_5').text == 'omega'
        source.exists()

        root?.deleteDir()
    }

    def 'should skip dirs when copying directory' () {

        given:
        def root = Files.createTempDirectory('test')
        def source = root.resolve('source')
        def skip = new SkipDirOption('.fusion')

        new FileTreeBuilder(root.toFile())
                .dir('source') {
                    file('file_1','alpha')
                    dir('.fusion') {
                        file('trace.json', '{}')
                    }
                    dir('dir1')  {
                        file('file_2', 'beta')
                        dir('.fusion') {
                            dir('chks') {
                                file('part_0', 'xxx')
                            }
                        }
                    }
                }

        when:
        def target = root.resolve('copy')
        FileHelper.copyPath(source, target, skip)
        then:
        target.resolve('file_1').text == 'alpha'
        target.resolve('dir1/file_2').text == 'beta'
        !target.resolve('.fusion').exists()
        !target.resolve('dir1/.fusion').exists()

        when:
        target = createInMemTempDir().resolve('copy')
        FileHelper.copyPath(source, target, skip)
        then:
        target.resolve('file_1').text == 'alpha'
        target.resolve('dir1/file_2').text == 'beta'
        !target.resolve('.fusion').exists()
        !target.resolve('dir1/.fusion').exists()

        when:
        // the root dir is never skipped
        target = root.resolve('copy-fusion')
        FileHelper.copyPath(source.resolve('.fusion'), target, skip)
        then:
        target.resolve('trace.json').text == '{}'

        when:
        // the option is not passed to the provider when copying a file
        target = root.resolve('file_1.copy')
        FileHelper.copyPath(source.resolve('file_1'), target, skip)
        then:
        target.text == 'alpha'

        when:
        // without the option the dirs are copied
        target = root.resolve('copy-all')
        FileHelper.copyPath(source, target)
        then:
        target.resolve('dir1/.fusion/chks/part_0').text == 'xxx'

        cleanup:
        root?.deleteDir()
    }

    def 'should skip dirs failing to be accessed when copying directory' () {

        given:
        def root = Files.createTempDirectory('test')
        def source = root.resolve('source')
        def skip = new SkipDirOption('.fusion')
        new FileTreeBuilder(root.toFile())
                .dir('source') {
                    file('file_1','alpha')
                    dir('dir1')  {
                        file('file_2', 'beta')
                    }
                }
        // a link to an ancestor dir makes the walker fail before `preVisitDirectory` is invoked
        Files.createSymbolicLink(source.resolve('dir1/.fusion'), source)

        when:
        def target = root.resolve('copy')
        FileHelper.copyPath(source, target, skip)
        then:
        target.resolve('file_1').text == 'alpha'
        target.resolve('dir1/file_2').text == 'beta'
        !target.resolve('dir1/.fusion').exists()

        when:
        FileHelper.copyPath(source, root.resolve('copy-all'))
        then:
        thrown(FileSystemLoopException)

        cleanup:
        root?.deleteDir()
    }

    def 'should copy path content' () {

        given:
        def folder = Files.createTempDirectory('test')
        folder.resolve('source').mkdir()
        folder.resolve('target').mkdir()

        folder.resolve('source/file.txt').text = 'hello world'
        folder.resolve('source/file.txt').mklink(folder.resolve('source/link.txt'))
        folder.resolve('source/dir-x').mkdir()
        folder.resolve('source/dir-x/content.txt').text = 'foo'
        folder.resolve('source/dir-x').mklink(folder.resolve('source/link-dir'))

        when:
        def s = folder.resolve('source/link.txt')
        def t = folder.resolve('target/file-b.txt')
        FileHelper.copyPath(s,t)
        then:
        t.text == 'hello world'
        Files.isRegularFile(t)

        when:
        s = folder.resolve('source/link.txt')
        t = folder.resolve('target/file-c.txt')
        FileHelper.copyPath(s,t, LinkOption.NOFOLLOW_LINKS)
        then:
        t.text == 'hello world'
        Files.isSymbolicLink(t)

        when:
        s = folder.resolve('source/link-dir')
        t = folder.resolve('target/copy-dir')
        FileHelper.copyPath(s,t)
        then:
        Files.isDirectory(t)
        t.resolve('content.txt').text == 'foo'

        when:
        s = folder.resolve('source/link-dir')
        t = folder.resolve('target/link-dir')
        FileHelper.copyPath(s,t, LinkOption.NOFOLLOW_LINKS)
        then:
        Files.isSymbolicLink(t)
        Files.isDirectory(t)
        t.resolve('content.txt').text == 'foo'

        cleanup:
        folder?.deleteDir()
    }

    def 'should move file path to foreign file system' () {

        given:
        def target = createInMemTempDir()
        def source = Files.createTempDirectory('test')
        def file = source.resolve('file.txt')
        def copy = target.resolve('copy.txt')
        file.text = 'Hello world'

        when:
        FileHelper.movePath(file, copy)
        then:
        copy.text == 'Hello world'
        !file.exists()

    }

    def 'should move dir path to foreign file system' () {

        given:
        def root = Files.createTempDirectory('test')
        def source = root.resolve('source')
        def target = createInMemTempDir().resolve('copy')

        new FileTreeBuilder(root.toFile())
                .dir('source') {
                    file('file_1','alpha')
                    file('file_2','beta')
                    dir('dir1')  {
                        file('file_3', 'delta')
                    }
                    dir('dir2') {
                        file('file_4', 'gamma')
                        dir('dir3') {
                            file('file_5', 'omega')
                        }
                    }
        }

        when:
        FileHelper.movePath(source, target)
        then:
        target.isDirectory()
        target.resolve('file_1').text == 'alpha'
        target.resolve('file_2').text == 'beta'
        target.resolve('dir1/file_3').text == 'delta'
        target.resolve('dir2/file_4').text == 'gamma'
        target.resolve('dir2/dir3/file_5').text == 'omega'
        !source.exists()

        cleanup:
        root?.deleteDir()

    }

    def 'should move dir path to local file system' () {

        given:
        def root = Files.createTempDirectory('test')
        def source = root.resolve('source')
        def target = root.resolve('copy')

        new FileTreeBuilder(root.toFile())
                .dir('source') {
                    file('file_1','alpha')
                    file('file_2','beta')
                    dir('dir1')  {
                        file('file_3', 'delta')
                    }
                    dir('dir2') {
                        file('file_4', 'gamma')
                        dir('dir3') {
                            file('file_5', 'omega')
                        }
                    }
        }

        when:
        FileHelper.movePath(source, target)
        then:
        target.isDirectory()
        target.resolve('file_1').text == 'alpha'
        target.resolve('file_2').text == 'beta'
        target.resolve('dir1/file_3').text == 'delta'
        target.resolve('dir2/file_4').text == 'gamma'
        target.resolve('dir2/dir3/file_5').text == 'omega'
        !source.exists()

        cleanup:
        root?.deleteDir()

    }

    def 'should delete file or a directory'() {

        given:
        def folder = Files.createTempDirectory('test')

        def file_1 = folder.resolve('file_1')
        def file_2 = folder.resolve('file_2')
        def dir_1 = folder.resolve('dir_1')
        def dir_2 = folder.resolve('dir_2')
        def link_to_dir_2 = folder.resolve('link_to_dir_2')
        def link_to_file_2 = folder.resolve('link_to_file_2')
        def link_to_missing = folder.resolve('link_to_missing')

        Files.createFile(file_1)
        Files.createFile(file_2)
        Files.createDirectory(dir_1)
        Files.createDirectory(dir_2)
        Files.createSymbolicLink(link_to_file_2, file_2)
        Files.createSymbolicLink(link_to_dir_2, dir_2)
        Files.createSymbolicLink(link_to_missing, folder.resolve('missing'))

        Files.createFile(dir_1.resolve('hello'))
        Files.createDirectory(dir_1.resolve('sub_dir'))
        Files.createFile(dir_1.resolve('sub_dir/world'))

        expect:
        FileHelper.deletePath(file_1)
        // delete the file
        !Files.exists(file_1)

        FileHelper.deletePath(dir_1)
        // delete directory including sub directory
        !Files.exists(dir_1)

        FileHelper.deletePath(link_to_file_2)
        // delete the symlink but not the target file
        !Files.exists(link_to_file_2 )
        !Files.exists(link_to_file_2, LinkOption.NOFOLLOW_LINKS)
        Files.exists(file_2)

        FileHelper.deletePath(link_to_dir_2)
        // delete the symlink but not the target dir
        !Files.exists(link_to_dir_2)
        !Files.exists(link_to_dir_2, LinkOption.NOFOLLOW_LINKS)
        Files.exists(dir_2)     // <-- note: delete the symlink but not the target file

        FileHelper.deletePath(link_to_missing)
        // delete the symlink
        !Files.exists(link_to_missing)
        !Files.exists(link_to_missing, LinkOption.NOFOLLOW_LINKS)

        cleanup:
        folder?.deleteDir()

    }

    def 'should read file attributes' () {
        given:
        def folder = Files.createTempDirectory('test')

        def file_1 = folder.resolve('file_1.txt')
        def dir_1 = folder.resolve('dir_1')
        def link_to_file = folder.resolve('link_1')
        def link_to_dir = folder.resolve('link_2')

        when:
        Files.createFile(file_1)
        then:
        FileHelper.readAttributes(file_1).isRegularFile()

        when:
        Files.createSymbolicLink(link_to_file, file_1)
        then:
        FileHelper.readAttributes(link_to_file).isRegularFile()
        FileHelper.readAttributes(link_to_file,NOFOLLOW_LINKS).isSymbolicLink()

        when:
        Files.createDirectory(dir_1)
        then:
        FileHelper.readAttributes(dir_1).isDirectory()

        when:
        Files.createSymbolicLink(link_to_dir, dir_1)
        then:
        FileHelper.readAttributes(link_to_dir).isDirectory()
        FileHelper.readAttributes(link_to_dir,NOFOLLOW_LINKS).isSymbolicLink()

        when:
        Files.delete(file_1)
        then:
        FileHelper.readAttributes(link_to_file) == null

        cleanup:
        folder?.deleteDir()
    }

    def 'should check if glob is allowed' () {

        given:
        def provider = new FakeFileSystemProvider(SCHEME)
        def fs = [provider: { provider }] as FileSystem
        def path = [getFileSystem: { fs }] as Path

        expect:
        FileHelper.isGlobAllowed(path) == EXPECTED

        where:
        SCHEME      | EXPECTED
         'file'     |  true
         's3'       |  true
         'http'     |  false
         'https'    |  false
         'ftp'      |  false
         'ftps'     |  false
    }

    @Unroll
    def 'should return an identifier given file #PATH'() {

        expect:
        FileHelper.getIdentifier(Paths.get(PATH)) == EXPECTED

        where:
        PATH                | EXPECTED
        'foo/bar.nf.txt'    | 'bar'
        'foo-bar-baz.nf'    | 'foo_bar_baz'
        '123-fo0'           | '_23_fo0'
        '--a  b  c'         | '_a_b_c'
    }

    @Unroll
    def 'should get url protocol' () {
        expect:
        FileHelper.getUrlProtocol(STR)  == EXPECTED
        where:
        EXPECTED    | STR
        'ftp'       | 'ftp://abc.com'
        's3'        | 's3://bucket/abc'
        'file'      | 'file:/foo/bar'       // <-- this is a valid protocol scheme, representing the absolute path `/foo/bar`
        'file'      | 'file://foo.io/bar'   // <-- file path representing the file `/bar` located in the host `foo.io`
        'file'      | 'file:///foo/bar'     // <-- file path representing the absolute path `/foo/bar` with an empty host name
        and:
        null        | 's3:/bucket/abc'      // <-- null because is missing a slash
        null        | '3s://bucket/abc'     // <-- null because uri cannot start with a digit
        null        | 'abc:xyz'             // <-- null because is an invalid scheme prefix
        null        | '/a/bc/'              // <-- null because there's no scheme
    }

    @Unroll
    def 'should find base url #STR' () {
        expect:
        FileHelper.baseUrl(STR) == BASE

        where:
        BASE                | STR
        null                | null
        'http://foo.com'    | 'http://foo.com'
        'http://foo.com'    | 'http://foo.com/abc'
        'http://foo.com'    | 'http://foo.com/abc/mskd0fs =ds0f'
        and:
        'https://foo.com'    | 'https://foo.com'
        'https://foo.com'    | 'https://foo.com/abc'
        'https://foo.com'    | 'https://foo.com/abc/mskd0fs =ds0f'
        and:
        'https://foo.com'    | 'HTTPS://FOO.COM'
        'https://foo.com'    | 'HTTPS://FOO.COM/ABC'
        'https://foo.com'    | 'HTTPS://FOO.COM/ABC/MSKD0FS =DS0F'
        and:
        'https://foo.com:80' | 'https://foo.com:80'
        'https://foo.com:80' | 'https://foo.com:80/abc'
        'https://foo.com:80' | 'https://foo.com:80/abc/mskd0fs =ds0f'
        and:
        'file:/'             | 'file:/'
        'file:/'             | 'file:/foo/bar'
        'file:///'           | 'file:///'
        'file:///'           | 'file:///foo/bar/baz/'
        'file://foo'         | 'file://foo/bar/baz/'    // <-- `foo` in this case is considered the host name
        and:
        'ftp://foo.com:80'   | 'ftp://foo.com:80'
        'ftp://foo.com:80'   | 'ftp://foo.com:80/abc'
        's3://foo.com:80'    | 's3://foo.com:80/abc'
        and:
        'dx://project-123'   | 'dx://project-123'
        'dx://project-123:'  | 'dx://project-123:'
        'dx://project-123:'  | 'dx://project-123:/abc'
        and:
        null                 | 'blah'
        null                 | '/blah'
        null                 | 'file:'
        null                 | 'file://'
        null                 | 'http:/xyz.com'
        null                 | '1234://xyz'
        null                 | '1234://xyz.com/abc'
    }

    @Unroll
    def 'should detect shared file system type'() {
        expect:
        FileHelper.isSharedFsType(TYPE) == EXPECTED

        where:
        TYPE        | EXPECTED
        'nfs'       | true
        'lustre'    | true
        'ceph'      | true
        'beegfs'    | true
        'gpfs'      | true
        'ext2/ext3' | false
        'xfs'       | false
        'overlayfs' | false
        'tmpfs'     | false
        null        | false
    }

    def 'should check symlink status'() {
        given:
        def folder = Files.createTempDirectory('test')
        def dirReal = folder.resolve('x/y/z'); dirReal.mkdirs()
        def link = Files.createSymbolicLink(folder.resolve('link'), folder.resolve('x'))

        expect:
        !FileHelper.isPathSymlink(Path.of('/opt'))
        !FileHelper.isPathSymlink(Path.of('/unknown'))
        and:
        Files.exists(link)
        Files.isSymbolicLink(link)
        FileHelper.isPathSymlink(link)
        and:
        Files.exists(link.resolve('y/z'))
        FileHelper.isPathSymlink(link.resolve('y/z'))

        cleanup:
        folder?.deleteDir()
    }

    @Unroll
    def 'should return file base dir'() {
        given:
        SysEnv.push(NXF_FILE_ROOT: BASE_DIR)
        expect:
        FileHelper.fileRootDir() == EXPECTED
        cleanup:
        SysEnv.pop()

        where:
        BASE_DIR            | EXPECTED
        null                | null
        '/foo/bar'          | Paths.get('/foo/bar')
        'http://foo/bar'    | Paths.get(new URI('http://foo/bar'))
    }

    def 'should convert to canonical path' () {
        expect:
        FileHelper.toCanonicalPath(VALUE) == EXPECTED

        where:
        VALUE                       | EXPECTED
        null                        | null
        'file.txt'                  | Paths.get('file.txt').toAbsolutePath()
        Paths.get('file.txt')       | Paths.get('file.txt').toAbsolutePath()
        and:
        '/file.txt'                 | Paths.get('/file.txt')
        Paths.get('/file.txt')      | Paths.get('/file.txt')
        and:
        'http://foo/file.txt'       | Paths.get(new URI('http://foo/file.txt'))
        'http://foo/some///file.txt'| Paths.get(new URI('http://foo/some/file.txt'))
        Paths.get(new URI('http://foo/file.txt'))      | Paths.get(new URI('http://foo/file.txt'))

    }

    @Unroll
    def 'should convert to canonical path with base' () {
        given:
        SysEnv.push(NXF_FILE_ROOT: 'http://host.com/work')

        expect:
        FileHelper.toCanonicalPath(VALUE) == EXPECTED

        cleanup:
        SysEnv.pop()

        where:
        VALUE                       | EXPECTED
        null                        | null
        'file.txt'                  | Paths.get(new URI('http://host.com/work/file.txt'))
        Paths.get('file.txt')       |  Paths.get(new URI('http://host.com/work/file.txt'))
        and:
        './file.txt'                | Paths.get(new URI('http://host.com/work/file.txt'))
        '.'                         | Paths.get(new URI('http://host.com/work'))
        './'                        | Paths.get(new URI('http://host.com/work'))
        '../file.txt'               | Paths.get(new URI('http://host.com/file.txt'))
        and:
        '/file.txt'                 | Paths.get('/file.txt')
        Paths.get('/file.txt')      | Paths.get('/file.txt')

    }

    @Unroll
    def 'should remove invalid double slashed'  () {
        expect:
        FileHelper.normalisePathSlashes0(PATH) == EXPECTED
        where:
        PATH                                            | EXPECTED
        null                                            | null
        'foo'                                           | 'foo'
        'http://foo/bar'                                | 'http://foo/bar'
        '/some/file'                                    | '/some/file'
        '//some/file'                                   | '//some/file'             // <-- by design ignore multi-slash at root
        'file:/some/file'                               | 'file:/some/file'
        'file://some/file'                              | 'file://some/file'
        'file:///some/file'                             | 'file:///some/file'
        'http://example.com//path//to//resource'            | 'http://example.com/path/to/resource'
        'https://example.com////another///path/'            | 'https://example.com/another/path/'
        'https://example.com////another///path//'           | 'https://example.com/another/path/'
        'https://example.com////another///path/?and////'    | 'https://example.com/another/path/?and////'
        'https://example.com////another///path//?and////'   | 'https://example.com/another/path/?and////'
        's3://example.com////another///path//?and////'      | 's3://example.com/another/path/?and////'
        's3:///example.com////another///path'               | 's3:///example.com/another/path'
        'ftp://example.com//file//path'                     | 'ftp://example.com/file/path'
    }

    def 'getAttemptFromPath parses the attempt from the suffix of a work dir'() {
        expect:
        FileHelper.getAttemptFromPath(PATH == null ? null : Paths.get(PATH)) == ATTEMPT

        where:
        PATH                                            | ATTEMPT
        null                                            | 1
        '/work/ab/cdef0123456789abcdef0123456789'       | 1
        '/work/ab/cdef0123456789abcdef0123456789-2'     | 2
        '/work/ab/cdef0123456789abcdef0123456789-12'    | 12
    }

    def 'getTaskHashFromPath parses the task hash from a work dir path, with or without an attempt suffix'() {
        given:
        def work = Paths.get('/work')
        def hash = 'abcdef0123456789abcdef0123456789'

        expect: 'the two-level <2hex>/<30hex> layout'
        FileHelper.getTaskHashFromPath(Paths.get("/work/ab/cdef0123456789abcdef0123456789/out.bam"), work).toString() == hash
        FileHelper.getTaskHashFromPath(Paths.get("/work/ab/cdef0123456789abcdef0123456789"), work).toString() == hash

        and: 'an attempt suffix on the leaf is tolerated -- the attempt is a path segment, not part of the hash'
        FileHelper.getTaskHashFromPath(Paths.get("/work/ab/cdef0123456789abcdef0123456789-2/out.bam"), work).toString() == hash
        FileHelper.getTaskHashFromPath(Paths.get("/work/ab/cdef0123456789abcdef0123456789-12/sub/out.bam"), work).toString() == hash

        and: 'anything else is not a task work dir'
        FileHelper.getTaskHashFromPath(Paths.get("/work/ab"), work) == null
        FileHelper.getTaskHashFromPath(Paths.get("/work/stage-1234/foo"), work) == null
        FileHelper.getTaskHashFromPath(Paths.get("/work/ab/not-a-hash/out.bam"), work) == null
        FileHelper.getTaskHashFromPath(Paths.get("/work/ab/cdef0123456789abcdef0123456789-x/out.bam"), work) == null
        FileHelper.getTaskHashFromPath(Paths.get("/elsewhere/ab/cdef0123456789abcdef0123456789/out.bam"), work) == null
    }

    def 'getTaskDirFromPath returns the directory the file is really in, attempt suffix included'() {
        given:
        def work = Paths.get('/work')

        expect: 'the unsuffixed layout'
        FileHelper.getTaskDirFromPath(Paths.get("/work/ab/cdef0123456789abcdef0123456789/out.bam"), work) ==
                Paths.get("/work/ab/cdef0123456789abcdef0123456789")

        and: 'an attempt dir resolves to ITSELF, not to the unsuffixed sibling getWorkFolder builds'
        FileHelper.getTaskDirFromPath(Paths.get("/work/ab/cdef0123456789abcdef0123456789-2/out.bam"), work) ==
                Paths.get("/work/ab/cdef0123456789abcdef0123456789-2")
        FileHelper.getTaskDirFromPath(Paths.get("/work/ab/cdef0123456789abcdef0123456789-12/sub/out.bam"), work) ==
                Paths.get("/work/ab/cdef0123456789abcdef0123456789-12")

        and: 'so relativizing an output against it never yields a `..` segment'
        def src = Paths.get("/work/ab/cdef0123456789abcdef0123456789-2/sub/out.bam")
        FileHelper.getTaskDirFromPath(src, work).relativize(src).toString() == 'sub/out.bam'

        and: 'anything that is not a task work dir has none'
        FileHelper.getTaskDirFromPath(Paths.get("/work/ab"), work) == null
        FileHelper.getTaskDirFromPath(Paths.get("/work/stage-1234/foo"), work) == null
        FileHelper.getTaskDirFromPath(Paths.get("/work/ab/not-a-hash/out.bam"), work) == null
        FileHelper.getTaskDirFromPath(Paths.get("/elsewhere/ab/cdef0123456789abcdef0123456789/out.bam"), work) == null
    }
    def 'should delete a local directory and rethrow when it cannot be deleted' () {
        given:
        def folder = Files.createTempDirectory('test')
        def missing = folder.resolve('missing')

        when:
        FileHelper.deleteDirEntry(folder)
        then:
        !Files.exists(folder)

        when:
        // the exemption applies to object-store paths only, a local path must still fail
        FileHelper.deleteDirEntry(missing)
        then:
        thrown(NoSuchFileException)

        cleanup:
        folder?.deleteDir()
    }

    def 'should ignore a missing #SCHEME prefix directory' () {
        given:
        def provider = new FakeFileSystemProvider(SCHEME) {
            void delete(Path path) { throw new NoSuchFileException('dir') }
        }
        def fs = [provider: { provider }] as FileSystem
        def dir = [getFileSystem: { fs }, toUri: { new URI("$SCHEME://bucket/dir") }] as Path

        when:
        FileHelper.deleteDirEntry(dir)
        then:
        noExceptionThrown()

        where:
        SCHEME << ['gs', 's3', 'az']
    }

    def 'should register a provider without installing it in the JDK' () {
        when:
        def provider = FileHelper.getOrInstallProvider(FakeFileSystemProvider)
        then:
        provider instanceof FakeFileSystemProvider
        FileHelper.getProviderFor('fake').is(provider)
        FileHelper.getOrInstallProvider(FakeFileSystemProvider).is(provider)
        !FileSystemProvider.installedProviders().any { it.scheme == 'fake' }
        FileHelper.getProviderSchemes().containsAll(['file', 'fake'])

        cleanup:
        FileHelper.providersMap.remove('fake')
    }

    static class FakeFileSystemProvider extends FileSystemProvider {
        final String scheme
        FakeFileSystemProvider(String scheme='fake') { this.scheme = scheme }
        String getScheme() { scheme }
        FileSystem newFileSystem(URI uri, Map<String,?> env) { throw new UnsupportedOperationException() }
        FileSystem getFileSystem(URI uri) { throw new UnsupportedOperationException() }
        Path getPath(URI uri) { throw new UnsupportedOperationException() }
        SeekableByteChannel newByteChannel(Path path, Set<? extends OpenOption> options, FileAttribute<?>... attrs) { throw new UnsupportedOperationException() }
        DirectoryStream<Path> newDirectoryStream(Path dir, DirectoryStream.Filter<? super Path> filter) { throw new UnsupportedOperationException() }
        void createDirectory(Path dir, FileAttribute<?>... attrs) { throw new UnsupportedOperationException() }
        void delete(Path path) { throw new UnsupportedOperationException() }
        void copy(Path source, Path target, CopyOption... options) { throw new UnsupportedOperationException() }
        void move(Path source, Path target, CopyOption... options) { throw new UnsupportedOperationException() }
        boolean isSameFile(Path path, Path path2) { throw new UnsupportedOperationException() }
        boolean isHidden(Path path) { throw new UnsupportedOperationException() }
        FileStore getFileStore(Path path) { throw new UnsupportedOperationException() }
        void checkAccess(Path path, AccessMode... modes) { throw new UnsupportedOperationException() }
        <V extends FileAttributeView> V getFileAttributeView(Path path, Class<V> type, LinkOption... options) { throw new UnsupportedOperationException() }
        <A extends BasicFileAttributes> A readAttributes(Path path, Class<A> type, LinkOption... options) { throw new UnsupportedOperationException() }
        Map<String,Object> readAttributes(Path path, String attributes, LinkOption... options) { throw new UnsupportedOperationException() }
        void setAttribute(Path path, String attribute, Object value, LinkOption... options) { throw new UnsupportedOperationException() }
    }

    /**
     * Minimal FileSystem wrapper around Jimfs that records directories traversed during walkFileTree
     * and optionally simulates remote object-store quirks (UnsupportedOperationException from
     * getPathMatcher as on S3/Azure, and trailing '/' on directory paths as on GCS).
     */
    static class TrackingFileSystem extends FileSystem {
        @Delegate final FileSystem delegate
        final TrackingFileSystemProvider provider
        final boolean throwOnGetPathMatcher
        final boolean trailingSlashOnDir
        final Set<String> listedDirs = new LinkedHashSet<>()

        TrackingFileSystem(FileSystem delegate, boolean throwOnGetPathMatcher, boolean trailingSlashOnDir) {
            this.delegate = delegate
            this.throwOnGetPathMatcher = throwOnGetPathMatcher
            this.trailingSlashOnDir = trailingSlashOnDir
            this.provider = new TrackingFileSystemProvider(this)
        }

        Path wrap(Path p, boolean allowSlash = true) { p == null ? null : new TrackingPath(this, p, allowSlash) }
        static Path unwrap(Path p) { p instanceof TrackingPath ? ((TrackingPath) p).delegate : p }

        @Override FileSystemProvider provider() { provider }
        @Override Path getPath(String first, String... more) { wrap(delegate.getPath(first, more)) }
        @Override PathMatcher getPathMatcher(String syntaxAndPattern) {
            if( throwOnGetPathMatcher ) throw new UnsupportedOperationException()
            return delegate.getPathMatcher(syntaxAndPattern)
        }
    }

    static class TrackingFileSystemProvider extends FakeFileSystemProvider {
        final TrackingFileSystem fs
        TrackingFileSystemProvider(TrackingFileSystem fs) { super('track'); this.fs = fs }

        @Override
        DirectoryStream<Path> newDirectoryStream(Path dir, DirectoryStream.Filter<? super Path> filter) throws IOException {
            final raw = TrackingFileSystem.unwrap(dir)
            final ds = raw.fileSystem.provider().newDirectoryStream(raw, { Path p -> filter == null || filter.accept(fs.wrap(p)) })
            return new DirectoryStream<Path>() {
                @Override Iterator<Path> iterator() {
                    final it = ds.iterator()
                    return new Iterator<Path>() {
                        @Override boolean hasNext() { fs.listedDirs.add(raw.toString()); return it.hasNext() }
                        @Override Path next() { fs.wrap(it.next()) }
                    }
                }
                @Override void close() throws IOException { ds.close() }
            }
        }

        @Override
        <A extends BasicFileAttributes> A readAttributes(Path path, Class<A> type, LinkOption... options) throws IOException {
            final raw = TrackingFileSystem.unwrap(path)
            return raw.fileSystem.provider().readAttributes(raw, type, options)
        }
    }

    static class TrackingPath implements Path {
        @Delegate final Path delegate
        final TrackingFileSystem fs
        final boolean allowSlash

        TrackingPath(TrackingFileSystem fs, Path delegate, boolean allowSlash = true) {
            this.fs = fs; this.delegate = delegate; this.allowSlash = allowSlash
        }

        @Override FileSystem getFileSystem() { fs }
        @Override Path getFileName() { fs.wrap(delegate.fileName, false) }
        @Override Path resolve(Path other) { fs.wrap(delegate.resolve(TrackingFileSystem.unwrap(other))) }
        @Override Path resolveSibling(Path other) {
            fs.wrap(delegate.resolveSibling(TrackingFileSystem.unwrap(other)), other instanceof TrackingPath && ((TrackingPath) other).allowSlash)
        }
        @Override Path relativize(Path other) {
            final raw = TrackingFileSystem.unwrap(other)
            final rel = delegate.relativize(raw)
            final slash = fs.trailingSlashOnDir && Files.isDirectory(raw, NOFOLLOW_LINKS) && rel.toString()
            return new TrackingPath(fs, rel, false) {
                @Override String toString() { slash ? "${delegate}/" : delegate.toString() }
            }
        }
        @Override int compareTo(Path other) { delegate.compareTo(TrackingFileSystem.unwrap(other)) }
        @Override boolean equals(Object o) { o instanceof TrackingPath && delegate == ((TrackingPath) o).delegate }
        @Override int hashCode() { delegate.hashCode() }
        @Override String toString() {
            final s = delegate.toString()
            return (allowSlash && fs.trailingSlashOnDir && s && !s.endsWith('/') && Files.isDirectory(delegate)) ? "${s}/" : s
        }
    }

}
