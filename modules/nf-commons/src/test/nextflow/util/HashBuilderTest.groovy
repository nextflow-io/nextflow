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

package nextflow.util

import java.nio.file.AccessDeniedException
import java.nio.file.FileSystem
import java.nio.file.Files
import java.nio.file.LinkOption
import java.nio.file.NoSuchFileException
import java.nio.file.OpenOption
import java.nio.file.Path
import java.nio.file.Paths
import java.nio.file.ProviderMismatchException
import java.nio.file.attribute.BasicFileAttributes
import java.nio.file.attribute.FileTime
import java.util.concurrent.atomic.AtomicInteger

import com.google.common.hash.Hashing
import com.google.common.jimfs.Configuration
import com.google.common.jimfs.Jimfs
import nextflow.Global
import nextflow.ISession
import nextflow.exception.AbortOperationException
import nextflow.file.FileHelperTest.FakeFileSystemProvider
import org.apache.commons.codec.digest.DigestUtils
import spock.lang.Specification
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class HashBuilderTest extends Specification {


    private Path inputPath(String scheme, String key = '/bucket/input', Closure lookup, Closure openStream = null) {
        def provider = new FakeFileSystemProvider(scheme) {
            @Override
            <A extends BasicFileAttributes> A readAttributes(Path path, Class<A> type, LinkOption... options) throws IOException {
                return (A)lookup(path)
            }
            @Override
            InputStream newInputStream(Path path, OpenOption... options) throws IOException {
                if( openStream != null )
                    return (InputStream)openStream(path)
                throw new UnsupportedOperationException()
            }
        }
        def fs = [provider: { provider }] as FileSystem
        return fakePath(fs, scheme, key)
    }

    private Path fakePath(FileSystem fs, String scheme, String key) {
        def uri = URI.create("${scheme}:/${key}")
        Path p
        p = [
            getFileSystem: { fs },
            toUri: { uri },
            toAbsolutePath: { p },
            toString: { key },
            startsWith: { Path other -> key.startsWith(other.toString()) }
        ] as Path
        return p
    }

    private BasicFileAttributes fileAttrs(long size, Long mtimeMillis, boolean regularFile = true, boolean directory = false) {
        return [
            size: { size },
            lastModifiedTime: { mtimeMillis != null ? FileTime.fromMillis(mtimeMillis) : null },
            isRegularFile: { regularFile },
            isDirectory: { directory }
        ] as BasicFileAttributes
    }

    def 'should not hash an S3 input by path alone when attribute lookup fails in #mode mode'() {
        given:
        def failure = new IOException('503 SlowDown')
        def path = inputPath('s3') { throw failure }

        when:
        HashBuilder.hashPath(path, null, mode)

        then:
        def error = thrown(AbortOperationException)
        error.cause.is(failure)

        where:
        mode << CacheHelper.HashMode.values()
    }

    def 'should fail on a denied S3 lookup'() {
        given:
        def path = inputPath('s3') { throw new AccessDeniedException('input') }

        when:
        HashBuilder.hashPath(path, null, CacheHelper.HashMode.STANDARD)

        then:
        thrown(AbortOperationException)
    }

    def 'should fail when S3 content read fails in #mode mode'() {
        given:
        def failure = new IOException('503 SlowDown')
        def attrs = fileAttrs(42L, 1234L)
        def path = inputPath('s3', "/bucket/content-${mode}", { attrs }, { throw failure })

        when:
        HashBuilder.hashPath(path, null, mode)

        then:
        def error = thrown(AbortOperationException)
        error.cause.is(failure)

        where:
        mode << [CacheHelper.HashMode.DEEP, CacheHelper.HashMode.SHA256]
    }

    def 'should prevent stale cache collision across failed S3 lookups and recover when service returns'() {
        given:
        def healthy = false
        def currentAttrs = fileAttrs(10L, 1000L)
        def path = inputPath('s3', '/bucket/changing-input') {
            if( !healthy )
                throw new IOException('503 SlowDown')
            return currentAttrs
        }

        when: 'first version fails attribute lookup'
        HashBuilder.hashPath(path, null, CacheHelper.HashMode.STANDARD)
        then:
        thrown(AbortOperationException)

        when: 'object changes behind the same URI and second lookup also fails'
        currentAttrs = fileAttrs(20L, 2000L)
        HashBuilder.hashPath(path, null, CacheHelper.HashMode.STANDARD)
        then:
        thrown(AbortOperationException)

        when: 'service recovers for both versions'
        healthy = true
        currentAttrs = fileAttrs(10L, 1000L)
        def v1Hash = HashBuilder.hashPath(path, null, CacheHelper.HashMode.STANDARD)
        currentAttrs = fileAttrs(20L, 2000L)
        def v2Hash = HashBuilder.hashPath(path, null, CacheHelper.HashMode.STANDARD)

        then:
        v1Hash != v2Hash
        v1Hash == HashBuilder.defaultHasher().putUnencodedChars('/bucket/changing-input').putLong(10L).putLong(1000L).hash()
        v2Hash == HashBuilder.defaultHasher().putUnencodedChars('/bucket/changing-input').putLong(20L).putLong(2000L).hash()
    }

    def 'should fail on an S3 directory lookup error and preserve healthy directory hash'() {
        given:
        def healthy = false
        def dirAttrs = fileAttrs(0L, null, false, true)
        def path = inputPath('s3', '/bucket/dir') {
            if( !healthy )
                throw new IOException('503 SlowDown')
            return dirAttrs
        }

        when:
        HashBuilder.hashPath(path, null, CacheHelper.HashMode.STANDARD)
        then:
        thrown(AbortOperationException)

        when:
        healthy = true
        def hash = HashBuilder.hashPath(path, null, CacheHelper.HashMode.STANDARD)
        then:
        hash == HashBuilder.defaultHasher().putUnencodedChars('/bucket/dir').putLong(0L).hash()
    }

    def 'should preserve the existing fallback for #scheme and #failure'() {
        given:
        def path = inputPath(scheme) { throw failure }

        expect:
        HashBuilder.hashPath(path, null, CacheHelper.HashMode.STANDARD) ==
            HashBuilder.defaultHasher().putUnencodedChars('/bucket/input').hash()

        where:
        scheme | failure
        's3'   | new NoSuchFileException('input')
        'file' | new IOException('unavailable')
        'http' | new IOException('404 Not Found')
        's3'   | new ProviderMismatchException('unsupported')
    }

    def 'should preserve the repository commit fallback for unreadable asset files'() {
        given:
        def provider = new FakeFileSystemProvider('file') {
            @Override
            <A extends BasicFileAttributes> A readAttributes(Path path, Class<A> type, LinkOption... options) throws IOException {
                throw new IOException('unreadable asset')
            }
        }
        def fs = [provider: { provider }] as FileSystem
        def baseDir = fakePath(fs, 'file', '/repo/pipeline')
        def asset = fakePath(fs, 'file', '/repo/pipeline/bin/helper.sh')
        Global.session = Mock(ISession) {
            getBaseDir() >> baseDir
            getCommitId() >> '123456'
        }

        expect:
        HashBuilder.hashPath(asset, null, CacheHelper.HashMode.STANDARD) ==
            HashBuilder.defaultHasher().putUnencodedChars('123456').hash()

        cleanup:
        Global.session = null
    }

    def 'should preserve healthy S3 hashes with zero weak hits and no extra metadata calls across 10000 paths'() {
        given:
        def lookups = new AtomicInteger(0)
        def attrsByKey = new HashMap<String, BasicFileAttributes>()
        def provider = new FakeFileSystemProvider('s3') {
            @Override
            <A extends BasicFileAttributes> A readAttributes(Path path, Class<A> type, LinkOption... options) throws IOException {
                lookups.incrementAndGet()
                def attrs = attrsByKey.get(path.toString())
                if( attrs == null )
                    throw new IOException('503 SlowDown')
                return (A)attrs
            }
        }
        def fs = [provider: { provider }] as FileSystem

        when:
        int weakHits = 0
        int aborted = 0
        int healthyMatched = 0
        for( int i = 0; i < 10_000; i++ ) {
            final String key = "/bucket/item-${i}"
            def path = fakePath(fs, 's3', key)
            if( i % 2 == 0 ) {
                try {
                    HashBuilder.hashPath(path, null, CacheHelper.HashMode.STANDARD)
                    weakHits++
                }
                catch( AbortOperationException ignored ) {
                    aborted++
                }
            }
            else {
                long size = 100L + i
                long mtime = 10_000L + i
                attrsByKey.put(key, fileAttrs(size, mtime))
                def mode = (i % 4 == 1) ? CacheHelper.HashMode.STANDARD : CacheHelper.HashMode.LENIENT
                def actual = HashBuilder.hashPath(path, null, mode)
                def expectedHasher = HashBuilder.defaultHasher().putUnencodedChars(key).putLong(size)
                if( mode == CacheHelper.HashMode.STANDARD )
                    expectedHasher.putLong(mtime)
                if( actual == expectedHasher.hash() )
                    healthyMatched++
            }
        }

        then:
        weakHits == 0
        aborted == 5_000
        healthyMatched == 5_000
        lookups.get() == 10_000
    }

    def testHashContent() {
        setup:
        def path1 = Files.createTempFile('test-hash-content',null)
        def path2 = Files.createTempFile('test-hash-content',null)
        def path3 = Files.createTempFile('test-hash-content',null)

        path1.text = '''
            line 1
            line 2
            line 3 the file content
            '''


        path2.text = '''
            line 1
            line 2
            line 3 the file content
            '''

        path3.text = '''
            line 1
            line 1
            line 1 the file content
            '''

        expect:
        HashBuilder.hashContent(path1) == HashBuilder.hashContent(path2)
        HashBuilder.hashContent(path1) != HashBuilder.hashContent(path3)
        HashBuilder.hashContent(path1, Hashing.md5()) == HashBuilder.hashContent(path2,Hashing.md5())
        HashBuilder.hashContent(path1, Hashing.md5()) != HashBuilder.hashContent(path3,Hashing.md5())

        cleanup:
        path1.delete()
        path2.delete()
        path3.delete()

    }

    def 'should validate is asset file'() {
        when:
        def BASE = Paths.get("/some/pipeline/dir")
        def ROOT = new File("/some/pipeline/")
        and:
        Global.session = Mock(ISession) { getBaseDir() >> BASE }
        then:
        !HashBuilder.isAssetFile(BASE.resolve('foo'), ROOT)


        when:
        Global.session = Mock(ISession) {
            getBaseDir() >> BASE
            getCommitId() >> '123456'
        }
        then:
        HashBuilder.isAssetFile(BASE.resolve('foo'), ROOT)
        and:
        !HashBuilder.isAssetFile(Paths.get('/other/dir'), ROOT)

        cleanup:
        Global.session = null
    }

    def 'should validate is asset file when not part of base directory'() {
        given:
        Global.session = Mock(ISession) {
            getBaseDir() >> Paths.get(BASE)
            getCommitId() >> COMMIT_ID
        }

        expect:
        HashBuilder.isAssetFile(Paths.get(PATH), new File(ROOT)) == EXPECTED

        cleanup:
        Global.session = null

        where:
        BASE                  | ROOT              | COMMIT_ID | PATH                       | EXPECTED
        "/some/pipeline/dir"  | "/some/pipeline/" | null      | "/some/pipeline/dir/foo"   | false
        "/some/pipeline/dir"  | "/some/pipeline/" | '123456'  | '/other/dir'               | false
        "/some/pipeline/dir"  | "/some/pipeline/" | '123456'  | '/some/pipeline/foo'       | true
        and:
        "/this/pipeline"      | "/that/pipeline/" | '123456'  | '/other/pipeline/foo'      | false
        "/this/pipeline"      | "/that/pipeline/" | '123456'  | '/this/pipeline/foo'       | true
        "/this/pipeline"      | "/that/pipeline/" | '123456'  | '/that/pipeline/foo'       | true
    }

    def 'should hash file content'() {
        given:
        def EXPECTED = '64ec88ca00b268e5ba1a35678a1b5316d212f4f366b2477232534a8aeca37f3c'
        def file = Files.writeString(Jimfs.newFileSystem(Configuration.unix()).getPath('/foo'), 'Hello world')
        expect:
        HashBuilder.hashFileSha256Impl0(file) == EXPECTED
        and:
        HashBuilder.hashFileSha256Impl0(file) == DigestUtils.sha256Hex(file.bytes)
    }

    def 'should hash dir content with sha256'() {
        given:
        def folder = Jimfs.newFileSystem(Configuration.unix()).getPath('/')
        folder.resolve('dir1').mkdir()
        folder.resolve('dir2').mkdir()
        and:
        folder.resolve('dir1/foo').text = "I'm foo"
        folder.resolve('dir1/bar').text = "I'm bar"
        folder.resolve('dir1/xxx/yyy').mkdirs()
        folder.resolve('dir1/xxx/foo1').text = "I'm foo within xxx"
        folder.resolve('dir1/xxx/yyy/bar1').text = "I'm bar 1 within yyy"
        folder.resolve('dir1/xxx/yyy/bar2').text = "I'm bar 2 within yyy"
        and:
        // create the same directory structure using a different
        // creation order, the resulting hash should be the same
        folder.resolve('dir2/bar').text = "I'm bar"
        folder.resolve('dir2/foo').text = "I'm foo"
        folder.resolve('dir2/xxx').mkdirs()
        folder.resolve('dir2/xxx/foo1').text = "I'm foo within xxx"
        folder.resolve('dir2/xxx/yyy').mkdirs()
        folder.resolve('dir2/xxx/yyy/bar2').text = "I'm bar 2 within yyy"
        folder.resolve('dir2/xxx/yyy/bar1').text = "I'm bar 1 within yyy"

        when:
        def hash1 = HashBuilder.hashDirSha256(HashBuilder.defaultHasher(), folder.resolve('dir1'), folder.resolve('dir1'))
        and:
        def hash2 = HashBuilder.hashDirSha256(HashBuilder.defaultHasher(), folder.resolve('dir2'), folder.resolve('dir2'))

        then:
        hash1.hash() == hash2.hash()
    }

    def 'directories with same content but different structure should yield different hashes'() {
        given:
        def folder = Jimfs.newFileSystem(Configuration.unix()).getPath('/')
        folder.resolve('dir1').mkdir()
        folder.resolve('dir2').mkdir()
        and:
        folder.resolve('dir1/foo').text = "I'm foo"
        folder.resolve('dir1/bar').text = "I'm bar"
        and:
        // the content of these files is intentionally swapped
        folder.resolve('dir2/foo').text = "I'm bar"
        folder.resolve('dir2/bar').text = "I'm foo"

        when:
        def hash1 = HashBuilder.hashDirSha256(HashBuilder.defaultHasher(), folder.resolve('dir1'), folder.resolve('dir1'))
        and:
        def hash2 = HashBuilder.hashDirSha256(HashBuilder.defaultHasher(), folder.resolve('dir2'), folder.resolve('dir2'))

        then:
        hash1.hash() != hash2.hash()
    }

    def 'should hash enums declared in scripts independently of the script location'() {
        given:
        def loader = new GroovyClassLoader()
        def enum1 = loader.parseClass('package _nf_script_aaaa; enum SampleType { TUMOR }')
        def enum2 = loader.parseClass('package _nf_script_bbbb; enum SampleType { TUMOR }')
        def enum3 = loader.parseClass('package foo; enum SampleType { TUMOR }')

        expect:
        hash(enum1.TUMOR) == hash(enum2.TUMOR)
        hash(enum1.TUMOR) == hash('SampleType.TUMOR')
        hash(enum3.TUMOR) == hash('foo.SampleType.TUMOR')
    }

    private static String hash(Object value) {
        value instanceof Enum
            ? CacheHelper.hasher(value).hash().toString()
            : Hashing.murmur3_128().newHasher().putUnencodedChars((String)value).hash().toString()
    }
}
