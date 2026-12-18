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

package nextflow.cloud.aws.nio.util

import software.amazon.awssdk.services.s3.S3Client
import software.amazon.awssdk.services.s3.model.HeadObjectRequest
import software.amazon.awssdk.services.s3.model.HeadObjectResponse
import software.amazon.awssdk.services.s3.model.ListObjectsV2Request
import software.amazon.awssdk.services.s3.model.ListObjectsV2Response
import spock.lang.Specification

class PluginClassLoaderS3ClientTest extends Specification {

    def 'should use the plugin classloader while invoking an operation' () {
        given:
        def delegate = Mock(S3Client)
        def client = new PluginClassLoaderS3Client(delegate)
        def original = new URLClassLoader(new URL[0], null)
        ClassLoader seen = null
        Thread.currentThread().setContextClassLoader(original)

        when:
        client.headObject(HeadObjectRequest.builder().bucket('foo').key('bar').build())
        then:
        1 * delegate.headObject(_ as HeadObjectRequest) >> {
            seen = Thread.currentThread().getContextClassLoader()
            HeadObjectResponse.builder().build()
        }
        seen === PluginClassLoaderS3Client.class.getClassLoader()
        Thread.currentThread().getContextClassLoader() === original

        when:
        client.headObject(HeadObjectRequest.builder().bucket('foo').key('bar').build())
        then:
        1 * delegate.headObject(_ as HeadObjectRequest) >> { throw new RuntimeException('boom') }
        thrown(RuntimeException)
        Thread.currentThread().getContextClassLoader() === original

        cleanup:
        Thread.currentThread().setContextClassLoader(PluginClassLoaderS3ClientTest.class.getClassLoader())
    }

    def 'should use the plugin classloader for each paginator page' () {
        given:
        def delegate = Mock(S3Client)
        def client = new PluginClassLoaderS3Client(delegate)
        def original = new URLClassLoader(new URL[0], null)
        def seen = []
        Thread.currentThread().setContextClassLoader(original)

        when:
        def pages = client.listObjectsV2Paginator(ListObjectsV2Request.builder().bucket('foo').build()).collect()
        then:
        2 * delegate.listObjectsV2(_ as ListObjectsV2Request) >> { ListObjectsV2Request req ->
            seen << Thread.currentThread().getContextClassLoader()
            req.continuationToken()
                ? ListObjectsV2Response.builder().isTruncated(false).build()
                : ListObjectsV2Response.builder().isTruncated(true).nextContinuationToken('t1').build()
        }
        pages.size() == 2
        seen.every { it === PluginClassLoaderS3Client.class.getClassLoader() }
        Thread.currentThread().getContextClassLoader() === original

        cleanup:
        Thread.currentThread().setContextClassLoader(PluginClassLoaderS3ClientTest.class.getClassLoader())
    }
}
