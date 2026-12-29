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

package nextflow.cloud.google.util

import java.lang.reflect.Proxy
import java.net.SocketTimeoutException
import java.nio.file.Files
import java.nio.file.attribute.BasicFileAttributes
import java.time.Duration as JavaDuration
import java.util.concurrent.atomic.AtomicInteger
import java.util.concurrent.atomic.AtomicLong

import com.google.api.core.ApiClock
import com.google.api.services.storage.model.StorageObject
import com.google.cloud.NoCredentials
import com.google.cloud.spi.ServiceRpcFactory
import com.google.cloud.storage.StorageException
import com.google.cloud.storage.StorageOptions
import com.google.cloud.storage.contrib.nio.CloudStorageConfiguration
import com.google.cloud.storage.contrib.nio.CloudStorageFileSystem
import com.google.cloud.storage.spi.v1.StorageRpc
import nextflow.Global
import nextflow.Session
import nextflow.cloud.google.GoogleOpts
import nextflow.cloud.google.config.GoogleRetryOpts
import spock.lang.Specification
import spock.lang.Unroll

/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class GsPathFactoryTest extends Specification {

    @Unroll
    def 'should create gs path #PATH' () {
        given:
        Global.session = Mock(Session) {
            getConfig() >> [google:[project:'foo', region:'x']]
        }
        and:
        def factory = new GsPathFactory()

        expect:
        factory.parseUri(PATH).toUriString() == PATH
        factory.parseUri(PATH).toString() == STR

        where:
        _ | PATH                | STR
        _ | 'gs://foo'          | ''
        _ | 'gs://foo/bar'      | '/bar'
        _ | 'gs://foo/bar/'     | '/bar/'   // Google SDK preserves trailing slash for pseudo-directories
        _ | 'gs://foo/b a r'    | '/b a r'
        _ | 'gs://f o o/bar'    | '/bar'
        _ | 'gs://f_o_o/bar'    | '/bar'
    }

    def 'should use requester pays' () {
        given:
        def session = Mock(Session) {
            getConfig() >> [google:[project:'foo', region:'x', enableRequesterPaysBuckets:true]]
        }
        and:
        def opts = GoogleOpts.fromSession(session)

        when:
        def storageConfig = GsPathFactory.getCloudStorageConfig(opts)

        then:
        storageConfig.userProject() == 'foo'
    }

    def 'should not use requester pays' () {
        given:
        def session = new Session()
        session.config = [google:[project:'foo', region:'x', lifeSciences: [:]]]
        and:
        def opts = GoogleOpts.fromSession(session)

        when:
        def storageConfig = GsPathFactory.getCloudStorageConfig(opts)

        then:
        storageConfig.userProject() == null
    }

    def 'should apply http timeout settings from config' () {
        given:
        def session = Mock(Session) {
            getConfig() >> [google:[httpConnectTimeout: CONNECT, httpReadTimeout: READ]]
        }
        and:
        def opts = GoogleOpts.fromSession(session)
        and:
        def retrySettings = GsStorageOptions.retrySettingsFor(opts)
        and:
        def storageOptions = GsPathFactory.getCloudStorageOptions(opts)
        and:
        def transportOptions = StorageOptions.getDefaultHttpTransportOptions().toBuilder()
        if( CONNECT ) transportOptions.setConnectTimeout( CONNECT_MILLIS )
        if( READ ) transportOptions.setReadTimeout( READ_MILLIS )

        expect:
        storageOptions == StorageOptions.getDefaultInstance().toBuilder()
            .setTransportOptions(transportOptions.build())
            .setRetrySettings(retrySettings)
            .build()
        and: 'maxDelay maps to maxRetryDelay while totalTimeout covers all attempts and backoff delays'
        storageOptions.getRetrySettings().getMaxRetryDelayDuration() == JavaDuration.ofSeconds(90)
        storageOptions.getRetrySettings().getTotalTimeoutDuration() == JavaDuration.ofMillis(EXPECTED_TOTAL_MILLIS)

        where:
        CONNECT | CONNECT_MILLIS | READ  | READ_MILLIS | EXPECTED_TOTAL_MILLIS
        null    | 60000          | null  | 60000       | (10L * 120_000L) + 307_000L
        '30s'   | 30000          | '30s' | 30000       | (10L * 60_000L) + 307_000L
        '60s'   | 60000          | '60s' | 60000       | (10L * 120_000L) + 307_000L
    }

    def 'should apply retry settings' () {
        given:
        def session = Mock(Session) {
            getConfig() >> [google:[storage:[retryPolicy: [maxAttempts: 5, maxDelay:'50s', multiplier: 500]]]]
        }

        when:
        def opts = GoogleOpts.fromSession(session)
        then:
        opts.storageOpts.retryPolicy.maxAttempts == 5
        opts.storageOpts.retryPolicy.maxDelaySecs() == 50
        opts.storageOpts.retryPolicy.multiplier == 500d

    }

    def 'should retry GCS readAttributes after a 120s read timeout instead of exhausting totalTimeout on attempt 1' () {
        given: 'default GoogleOpts where connect(60s) + read(60s) = 120s exceeds maxDelay(90s)'
        def opts = new GoogleOpts([:])
        def built = GsPathFactory.getCloudStorageOptions(opts)
        and: 'a fake clock that jumps 120s on the first timed-out HTTP RPC'
        def nowNanos = new AtomicLong(1_000_000_000L)
        def clock = new ApiClock() {
            @Override long nanoTime() { nowNanos.get() }
            @Override long millisTime() { nowNanos.get() / 1_000_000L }
        }
        def attempts = new AtomicInteger(0)
        def rpc = Proxy.newProxyInstance(
            StorageRpc.classLoader,
            [StorageRpc] as Class[],
            { proxy, method, args ->
                if( method.name == 'get' && args?.length == 2 && args[0] instanceof StorageObject ) {
                    def n = attempts.incrementAndGet()
                    if( n == 1 ) {
                        nowNanos.addAndGet(JavaDuration.ofSeconds(120).toNanos())
                        throw StorageException.translate(new SocketTimeoutException('Read timed out'))
                    }
                    return new StorageObject()
                        .setBucket('bucket')
                        .setName('work/ab/cdef/out.txt')
                        .setSize(BigInteger.valueOf(5L))
                }
                throw new UnsupportedOperationException("Unexpected StorageRpc call: ${method.name}")
            }
        ) as StorageRpc
        def options = StorageOptions.newBuilder()
            .setProjectId('test-project')
            .setCredentials(NoCredentials.getInstance())
            .setClock(clock)
            .setRetrySettings(built.getRetrySettings().toBuilder()
                .setInitialRetryDelayDuration(JavaDuration.ofMillis(1))
                .build())
            .setServiceRpcFactory({ StorageOptions o -> rpc } as ServiceRpcFactory<StorageOptions>)
            .build()
        def path = CloudStorageFileSystem.forBucket('bucket', CloudStorageConfiguration.DEFAULT, options)
            .getPath('/work/ab/cdef/out.txt')

        when:
        def attrs = Files.readAttributes(path, BasicFileAttributes)

        then: 'attempt 1 timed out after 120s, attempt 2 succeeded within retry budget'
        attempts.get() == 2
        attrs.size() == 5L
    }

    def 'should not retry permanent GCS permission errors' () {
        given:
        def opts = new GoogleOpts([:])
        def built = GsPathFactory.getCloudStorageOptions(opts)
        def attempts = new AtomicInteger(0)
        def rpc = Proxy.newProxyInstance(
            StorageRpc.classLoader,
            [StorageRpc] as Class[],
            { proxy, method, args ->
                if( method.name == 'get' && args?.length == 2 && args[0] instanceof StorageObject ) {
                    attempts.incrementAndGet()
                    throw new StorageException(403, 'Forbidden')
                }
                throw new UnsupportedOperationException("Unexpected StorageRpc call: ${method.name}")
            }
        ) as StorageRpc
        def options = StorageOptions.newBuilder()
            .setProjectId('test-project')
            .setCredentials(NoCredentials.getInstance())
            .setRetrySettings(built.getRetrySettings())
            .setServiceRpcFactory({ StorageOptions o -> rpc } as ServiceRpcFactory<StorageOptions>)
            .build()
        def path = CloudStorageFileSystem.forBucket('bucket', CloudStorageConfiguration.DEFAULT, options)
            .getPath('/work/ab/cdef/out.txt')

        when:
        Files.readAttributes(path, BasicFileAttributes)

        then:
        thrown(StorageException)
        attempts.get() == 1
    }
}
