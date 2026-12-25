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

import javax.xml.stream.XMLInputFactory

import com.ctc.wstx.stax.WstxInputFactory
import software.amazon.awssdk.services.s3.S3Client
import software.amazon.awssdk.services.s3.model.HeadObjectRequest
import software.amazon.awssdk.services.s3.model.HeadObjectResponse
import software.amazon.awssdk.services.s3.model.ListObjectsV2Request
import software.amazon.awssdk.services.s3.model.ListObjectsV2Response
import spock.lang.Specification

class PluginClassLoaderS3ClientTest extends Specification {

    ClassLoader saved

    // a classloader that can't see woodstox, like the app classloader in a real run
    ClassLoader isolated = new URLClassLoader(new URL[0], (ClassLoader) null)

    def setup() {
        saved = Thread.currentThread().getContextClassLoader()
    }

    def cleanup() {
        Thread.currentThread().setContextClassLoader(saved)
    }

    def 'should use the plugin classloader while invoking an operation' () {
        given:
        def delegate = Mock(S3Client)
        def client = new PluginClassLoaderS3Client(delegate)
        // after creating mocks, which Spock looks up through the context classloader
        Thread.currentThread().setContextClassLoader(isolated)
        ClassLoader seen = null
        XMLInputFactory factory = null

        when:
        client.headObject(HeadObjectRequest.builder().bucket('foo').key('bar').build())
        then:
        1 * delegate.headObject(_ as HeadObjectRequest) >> {
            seen = Thread.currentThread().getContextClassLoader()
            factory = XMLInputFactory.newInstance()
            HeadObjectResponse.builder().build()
        }
        seen === PluginClassLoaderS3Client.class.getClassLoader()
        factory instanceof WstxInputFactory
        Thread.currentThread().getContextClassLoader() === isolated

        when:
        client.headObject(HeadObjectRequest.builder().bucket('foo').key('bar').build())
        then:
        1 * delegate.headObject(_ as HeadObjectRequest) >> { throw new RuntimeException('boom') }
        thrown(RuntimeException)
        Thread.currentThread().getContextClassLoader() === isolated
    }

    def 'should use the plugin classloader for each paginator page' () {
        given:
        def delegate = Mock(S3Client)
        def client = new PluginClassLoaderS3Client(delegate)
        // after creating mocks, which Spock looks up through the context classloader
        Thread.currentThread().setContextClassLoader(isolated)
        def factories = []

        when:
        def pages = client.listObjectsV2Paginator(ListObjectsV2Request.builder().bucket('foo').build()).collect()
        then:
        2 * delegate.listObjectsV2(_ as ListObjectsV2Request) >> { ListObjectsV2Request req ->
            factories << XMLInputFactory.newInstance()
            req.continuationToken()
                ? ListObjectsV2Response.builder().isTruncated(false).build()
                : ListObjectsV2Response.builder().isTruncated(true).nextContinuationToken('t1').build()
        }
        pages.size() == 2
        factories.every { it instanceof WstxInputFactory }
        Thread.currentThread().getContextClassLoader() === isolated
    }

    def 'should not find woodstox without the wrapper' () {
        given:
        Thread.currentThread().setContextClassLoader(isolated)
        expect:
        !(XMLInputFactory.newInstance() instanceof WstxInputFactory)
    }
}
