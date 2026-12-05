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

package nextflow.cloud.aws.nio

import java.nio.ByteBuffer
import java.nio.charset.StandardCharsets
import java.nio.file.AccessDeniedException
import java.nio.file.Files
import java.nio.file.NoSuchFileException
import java.nio.file.Path
import java.nio.file.StandardOpenOption

import nextflow.cloud.aws.AwsClientFactory
import software.amazon.awssdk.auth.credentials.AwsBasicCredentials
import software.amazon.awssdk.auth.credentials.StaticCredentialsProvider
import software.amazon.awssdk.http.AbortableInputStream
import software.amazon.awssdk.http.ExecutableHttpRequest
import software.amazon.awssdk.http.HttpExecuteRequest
import software.amazon.awssdk.http.HttpExecuteResponse
import software.amazon.awssdk.http.SdkHttpClient
import software.amazon.awssdk.http.SdkHttpResponse
import software.amazon.awssdk.regions.Region
import spock.lang.Specification

/**
 * Offline end-to-end tests for {@link S3FileSystemProvider#newByteChannel} driven over a real
 * AWS SDK v2 {@code S3Client} with an in-memory {@link SdkHttpClient} transport stub.
 */
class S3ByteChannelTest extends Specification {

    static final String BUCKET = 'test-bucket'

    static class RecordedRequest {
        final String method
        final String path
        final byte[] body
        final Map<String, List<String>> headers

        RecordedRequest(String method, String path, byte[] body, Map<String, List<String>> headers) {
            this.method = method
            this.path = path
            this.body = body
            this.headers = headers
        }

        String header(String name) {
            final entry = headers.find { k, v -> k.equalsIgnoreCase(name) }
            return entry?.value ? entry.value.first() : null
        }
    }

    /** In-memory S3 HTTP transport supporting GET/PUT/DELETE and injectable PUT error responses. */
    static class StubS3Transport implements SdkHttpClient {
        final Map<String, byte[]> store = [:]
        final List<RecordedRequest> requests = []
        final Queue<Integer> putErrorStatuses = new ArrayDeque<>()

        @Override
        ExecutableHttpRequest prepareRequest(HttpExecuteRequest request) {
            return new ExecutableHttpRequest() {
                @Override
                HttpExecuteResponse call() {
                    final httpReq = request.httpRequest()
                    final method = httpReq.method().name()
                    final reqPath = httpReq.encodedPath()

                    // Ignore the S3Client constructor's caller-account listBuckets probe
                    if (reqPath == '/' || reqPath.isEmpty()) {
                        return response(404, errorXml('NoSuchBucket'))
                    }

                    final rawBody = request.contentStreamProvider()
                            .map { it.newStream().bytes }
                            .orElse(new byte[0])
                    final decodedBody = isAwsChunked(httpReq.headers()) ? decodeAwsChunked(rawBody) : rawBody
                    requests << new RecordedRequest(method, reqPath, decodedBody, httpReq.headers())

                    switch (method) {
                        case 'GET':
                            final content = store.get(reqPath)
                            if (content == null) {
                                return response(404, errorXml('NoSuchKey'))
                            }
                            return HttpExecuteResponse.builder()
                                    .response(SdkHttpResponse.builder()
                                            .statusCode(200)
                                            .putHeader('Content-Length', String.valueOf(content.length))
                                            .putHeader('ETag', '"etag-1"')
                                            .build())
                                    .responseBody(AbortableInputStream.create(new ByteArrayInputStream(content)))
                                    .build()

                        case 'PUT':
                            if (!putErrorStatuses.isEmpty()) {
                                final status = putErrorStatuses.poll()
                                final code = status == 503 ? 'SlowDown' : 'AccessDenied'
                                return response(status, errorXml(code))
                            }
                            store.put(reqPath, decodedBody)
                            return HttpExecuteResponse.builder()
                                    .response(SdkHttpResponse.builder()
                                            .statusCode(200)
                                            .putHeader('ETag', '"etag-2"')
                                            .build())
                                    .responseBody(AbortableInputStream.create(new ByteArrayInputStream(new byte[0])))
                                    .build()

                        case 'DELETE':
                            store.remove(reqPath)
                            return response(204, '')

                        default:
                            return response(405, errorXml('MethodNotAllowed'))
                    }
                }

                @Override
                void abort() { }
            }
        }

        @Override
        void close() { }

        List<RecordedRequest> requestsFor(String method) {
            return requests.findAll { it.method == method }
        }

        private static HttpExecuteResponse response(int status, String body) {
            final bytes = body.getBytes(StandardCharsets.UTF_8)
            return HttpExecuteResponse.builder()
                    .response(SdkHttpResponse.builder().statusCode(status).build())
                    .responseBody(AbortableInputStream.create(new ByteArrayInputStream(bytes)))
                    .build()
        }

        private static String errorXml(String code) {
            return "<?xml version=\"1.0\" encoding=\"UTF-8\"?><Error><Code>${code}</Code>" +
                    "<Message>${code}</Message><RequestId>req-1</RequestId></Error>"
        }

        private static boolean isAwsChunked(Map<String, List<String>> headers) {
            final sha = headers.find { k, v -> k.equalsIgnoreCase('x-amz-content-sha256') }?.value?.first()
            if (sha != null && sha.startsWith('STREAMING-')) {
                return true
            }
            final enc = headers.find { k, v -> k.equalsIgnoreCase('Content-Encoding') }?.value?.join(',')
            return enc != null && enc.contains('aws-chunked')
        }

        private static byte[] decodeAwsChunked(byte[] raw) {
            final out = new ByteArrayOutputStream()
            int i = 0
            while (i < raw.length) {
                int lineEnd = i
                while (lineEnd + 1 < raw.length && !(raw[lineEnd] == (byte) '\r' && raw[lineEnd + 1] == (byte) '\n')) {
                    lineEnd++
                }
                if (lineEnd + 1 >= raw.length) {
                    break
                }
                final header = new String(raw, i, lineEnd - i, StandardCharsets.UTF_8)
                final semi = header.indexOf(';')
                final sizeStr = (semi >= 0 ? header.substring(0, semi) : header).trim()
                final chunkSize = Integer.parseInt(sizeStr, 16)
                i = lineEnd + 2
                if (chunkSize == 0) {
                    break
                }
                out.write(raw, i, chunkSize)
                i += chunkSize + 2
            }
            return out.toByteArray()
        }
    }

    StubS3Transport transport
    software.amazon.awssdk.services.s3.S3Client sdkClient
    S3FileSystem fs
    List<Path> createdTempDirs

    def setup() {
        transport = new StubS3Transport()
        createdTempDirs = []
        sdkClient = software.amazon.awssdk.services.s3.S3Client.builder()
                .region(Region.US_EAST_1)
                .credentialsProvider(StaticCredentialsProvider.create(AwsBasicCredentials.create('key', 'secret')))
                .endpointOverride(URI.create('https://s3.local'))
                .forcePathStyle(true)
                .httpClient(transport)
                .build()
        final client = new S3Client(Mock(AwsClientFactory) { getS3Client(_, _) >> sdkClient }, new Properties(), false)
        final provider = new S3FileSystemProvider() {
            @Override
            protected Path createTempDir() throws IOException {
                final dir = super.createTempDir()
                createdTempDirs << dir
                return dir
            }
        }
        fs = new S3FileSystem(provider, client, URI.create("s3:///${BUCKET}/"), new Properties())
    }

    def cleanup() {
        sdkClient?.close()
    }

    private S3Path s3Path(String key) {
        return (S3Path) fs.getPath("/${BUCKET}/${key}")
    }

    def 'read-only newByteChannel and Files.readString do not upload on close'() {
        given:
        transport.store["/${BUCKET}/dir/readme.txt"] = 'hello from s3'.getBytes(StandardCharsets.UTF_8)
        final path = s3Path('dir/readme.txt')

        when:
        final text = Files.readString(path)
        final buf = ByteBuffer.allocate(5)
        Files.newByteChannel(path, StandardOpenOption.READ).withCloseable { ch ->
            ch.read(buf)
        }

        then:
        text == 'hello from s3'
        new String(buf.array(), StandardCharsets.UTF_8) == 'hello'
        transport.requestsFor('GET').size() == 2
        transport.requestsFor('PUT').isEmpty()
        transport.requestsFor('DELETE').isEmpty()
        createdTempDirs.size() == 2
        createdTempDirs.every { !Files.exists(it) }
    }

    def 'write channel upload survives transient 503 SlowDown retry and preserves metadata'() {
        given:
        transport.putErrorStatuses << 503
        final path = s3Path('dir/output.txt')
        path.setTags([env: 'prod'])
        // Deliberately differs from `.txt` MIME inference so dropping contentType fails the test
        path.setContentType('application/x-nf-test')
        final payload = ('retried-payload-' * 16)

        when:
        Files.newByteChannel(path, StandardOpenOption.WRITE, StandardOpenOption.CREATE).withCloseable { ch ->
            ch.write(ByteBuffer.wrap(payload.getBytes(StandardCharsets.UTF_8)))
        }

        then: 'SDK retried the 503 cleanly with the full payload on both attempts'
        final puts = transport.requestsFor('PUT')
        puts.size() == 2
        puts.every { new String(it.body, StandardCharsets.UTF_8) == payload }
        puts.every { it.header('x-amz-tagging') == 'env=prod' }
        puts.every { it.header('Content-Type') == 'application/x-nf-test' }
        new String(transport.store["/${BUCKET}/dir/output.txt"], StandardCharsets.UTF_8) == payload
        createdTempDirs.every { !Files.exists(it) }
    }

    def 'createFile and TRUNCATE_EXISTING upload empty objects without write calls'() {
        given:
        final createdPath = s3Path('dir/empty.txt')
        final truncatedPath = s3Path('dir/truncate-me.txt')
        transport.store["/${BUCKET}/dir/truncate-me.txt"] = 'previous content'.getBytes(StandardCharsets.UTF_8)

        when: 'Files.createFile opens [CREATE_NEW, WRITE] and closes immediately'
        Files.createFile(createdPath)
        and: 'TRUNCATE_EXISTING opens an existing file and closes without writing'
        Files.newByteChannel(truncatedPath, StandardOpenOption.WRITE, StandardOpenOption.TRUNCATE_EXISTING).close()

        then:
        transport.requestsFor('PUT').size() == 2
        transport.store["/${BUCKET}/dir/empty.txt"].length == 0
        transport.store["/${BUCKET}/dir/truncate-me.txt"].length == 0
        createdTempDirs.every { !Files.exists(it) }
    }

    def 'READ+WRITE skips upload when untouched and uploads after chained position().write() or truncate()'() {
        given:
        transport.store["/${BUCKET}/dir/rw.txt"] = 'hello world'.getBytes(StandardCharsets.UTF_8)
        final path = s3Path('dir/rw.txt')

        when: 'opened READ+WRITE and only read'
        Files.newByteChannel(path, StandardOpenOption.READ, StandardOpenOption.WRITE).withCloseable { ch ->
            ch.read(ByteBuffer.allocate(5))
        }
        then:
        transport.requestsFor('PUT').isEmpty()

        when: 'modified via chained position().write() and truncate()'
        Files.newByteChannel(path, StandardOpenOption.READ, StandardOpenOption.WRITE).withCloseable { ch ->
            ch.position(6).write(ByteBuffer.wrap('S3!!!'.getBytes(StandardCharsets.UTF_8)))
            ch.truncate(8)
        }
        then:
        transport.requestsFor('PUT').size() == 1
        new String(transport.store["/${BUCKET}/dir/rw.txt"], StandardCharsets.UTF_8) == 'hello S3'

        when: 'appended via Files.writeString(..., APPEND) which delegates through newByteChannel'
        Files.writeString(path, '!', StandardOpenOption.APPEND)
        then:
        transport.requestsFor('PUT').size() == 2
        new String(transport.store["/${BUCKET}/dir/rw.txt"], StandardCharsets.UTF_8) == 'hello S3!'
        createdTempDirs.every { !Files.exists(it) }
    }

    def 'DELETE_ON_CLOSE deletes remote object without uploading even in read-only mode'() {
        given:
        transport.store["/${BUCKET}/dir/ephemeral.txt"] = 'consume-once'.getBytes(StandardCharsets.UTF_8)
        final path = s3Path('dir/ephemeral.txt')

        when:
        final buf = ByteBuffer.allocate(12)
        Files.newByteChannel(path, StandardOpenOption.READ, StandardOpenOption.DELETE_ON_CLOSE).withCloseable { ch ->
            ch.read(buf)
        }

        then:
        new String(buf.array(), StandardCharsets.UTF_8) == 'consume-once'
        transport.requestsFor('PUT').isEmpty()
        transport.requestsFor('DELETE').size() == 1
        !transport.store.containsKey("/${BUCKET}/dir/ephemeral.txt")
        createdTempDirs.every { !Files.exists(it) }
    }

    def 'failed open propagates s3 NoSuchFileException and cleans up temp directory'() {
        given:
        final missing = s3Path('dir/missing.txt')

        when: 'read-only open of a missing object'
        Files.readString(missing)
        then:
        def e1 = thrown(NoSuchFileException)
        e1.file == "s3://${BUCKET}/dir/missing.txt"

        when: 'READ + CREATE ignores CREATE per NIO spec and still reports the s3 path'
        Files.newByteChannel(missing, StandardOpenOption.READ, StandardOpenOption.CREATE)
        then:
        def e2 = thrown(NoSuchFileException)
        e2.file == "s3://${BUCKET}/dir/missing.txt"

        and:
        transport.requestsFor('PUT').isEmpty()
        createdTempDirs.size() == 2
        createdTempDirs.every { !Files.exists(it) }
    }

    def 'permanent PUT failure on close propagates exception and cleans up temp directory'() {
        given:
        transport.putErrorStatuses << 403
        final path = s3Path('dir/denied.txt')

        when:
        Files.newByteChannel(path, StandardOpenOption.WRITE, StandardOpenOption.CREATE).withCloseable { ch ->
            ch.write(ByteBuffer.wrap('blocked'.getBytes(StandardCharsets.UTF_8)))
        }

        then:
        thrown(AccessDeniedException)
        transport.requestsFor('PUT').size() == 1
        createdTempDirs.size() == 1
        createdTempDirs.every { !Files.exists(it) }
    }
}
