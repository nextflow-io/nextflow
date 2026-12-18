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
import java.nio.file.Files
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
 * Tests for {@link S3FileSystemProvider#newByteChannel} over a real SDK client
 * with an in-memory transport.
 */
class S3ByteChannelTest extends Specification {

    /** In-memory S3 transport: serves GETs from {@code objects}, records PUT bodies, fails the first {@code putFailures} PUTs with 503. */
    static class StubTransport implements SdkHttpClient {
        Map<String, byte[]> objects = [:]
        List<String> methods = []
        List<byte[]> putBodies = []
        int putFailures = 0

        @Override
        ExecutableHttpRequest prepareRequest(HttpExecuteRequest request) {
            return new ExecutableHttpRequest() {
                @Override
                HttpExecuteResponse call() {
                    final method = request.httpRequest().method().name()
                    final path = request.httpRequest().encodedPath()
                    final provider = request.contentStreamProvider()
                    final body = provider.present ? provider.get().newStream().bytes : new byte[0]
                    methods << method
                    if( method == 'GET' && objects.containsKey(path) )
                        return response(200, objects[path])
                    if( method == 'PUT' ) {
                        putBodies << body
                        return response(putFailures-- > 0 ? 503 : 200, new byte[0])
                    }
                    return response(404, new byte[0])
                }

                @Override
                void abort() { }
            }
        }

        @Override
        void close() { }

        private static HttpExecuteResponse response(int status, byte[] body) {
            return HttpExecuteResponse.builder()
                    .response(SdkHttpResponse.builder().statusCode(status).putHeader('Content-Length', String.valueOf(body.length)).build())
                    .responseBody(AbortableInputStream.create(new ByteArrayInputStream(body)))
                    .build()
        }
    }

    StubTransport transport
    software.amazon.awssdk.services.s3.S3Client sdk
    S3FileSystem fs

    def setup() {
        transport = new StubTransport()
        sdk = software.amazon.awssdk.services.s3.S3Client.builder()
                .region(Region.US_EAST_1)
                .credentialsProvider(StaticCredentialsProvider.create(AwsBasicCredentials.create('key', 'secret')))
                .endpointOverride(URI.create('https://s3.local'))
                .forcePathStyle(true)
                .httpClient(transport)
                .build()
        final client = new S3Client(Mock(AwsClientFactory) { getS3Client(_, _) >> sdk }, new Properties(), false)
        fs = new S3FileSystem(new S3FileSystemProvider(), client, URI.create('s3:///bucket/'), new Properties())
        transport.methods.clear()
    }

    def cleanup() {
        sdk?.close()
    }

    def 'should not upload on close when reading'() {
        given:
        transport.objects['/bucket/data.txt'] = 'hello'.bytes
        def path = fs.getPath('/bucket/data.txt')

        expect:
        Files.readString(path) == 'hello'
        and:
        'GET' in transport.methods
        !('PUT' in transport.methods)
    }

    def 'should upload on close when writing'() {
        given:
        def path = fs.getPath('/bucket/out.txt')

        when:
        Files.newByteChannel(path, StandardOpenOption.WRITE, StandardOpenOption.CREATE).withCloseable { ch ->
            ch.write(ByteBuffer.wrap('payload'.bytes))
        }

        then:
        transport.putBodies.size() == 1
        new String(transport.putBodies[0]).contains('payload')
    }

    def 'should retry upload on close after a transient 503'() {
        given:
        transport.putFailures = 1
        def path = fs.getPath('/bucket/out.txt')

        when:
        Files.newByteChannel(path, StandardOpenOption.WRITE, StandardOpenOption.CREATE).withCloseable { ch ->
            ch.write(ByteBuffer.wrap('payload'.bytes))
        }

        then: 'both attempts carried the whole payload'
        transport.putBodies.size() == 2
        // bodies may use aws-chunked framing with per-attempt signatures, so only check the payload
        transport.putBodies.every { new String(it).contains('payload') }
    }
}
