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

package io.seqera.wave.plugin


import io.seqera.wave.api.ContainerConfig
import io.seqera.wave.api.ContainerLayer
import nextflow.script.bundle.ResourcesBundle
import nextflow.util.CacheHelper
import spock.lang.Specification
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class WaveAssetsTest extends Specification {

    def 'should compute hash key' () {
        given:
        def IMAGE = 'foo:latest'
        def BUNDLE = Mock(ResourcesBundle) { fingerprint() >> '12345' }

        expect:
        new WaveAssets(IMAGE).fingerprint() == CacheHelper.hasher([IMAGE]).hash().toString()

    }

    // if these hashes change, task hashes change and resume breaks
    def 'should keep container config fingerprint stable' () {
        given:
        def layer = new ContainerLayer(location: 'https://foo.com/layer.tar.gz', gzipDigest: 'sha256:123', gzipSize: 100, tarDigest: 'sha256:456')
        def fusion = new ContainerLayer(location: 'https://fusionfs.seqera.io/x.tar.gz', gzipDigest: 'sha256:789', gzipSize: 200, tarDigest: 'sha256:abc', skipHashing: true)
        def config = new ContainerConfig(entrypoint: ['/fusion'], cmd: ['run'], env: ['A=1','B=2'], workingDir: '/work', layers: [layer, fusion])

        expect:
        new WaveAssets('ubuntu:latest', 'linux/amd64', null, config).fingerprint() == 'b805bf547ecf57e4151b8a64346c020a'
        new WaveAssets('ubuntu:latest', 'linux/amd64', null, new ContainerConfig()).fingerprint() == 'e54244513bdb579e95bbb3595d16ce3b'
        new WaveAssets('ubuntu:latest', 'linux/amd64', null, new ContainerConfig(env: ['A=1'])).fingerprint() == '1008e746b3d8c57c4bf85e03adafeb6e'
    }

    def 'should validate container name' () {
        when:
        WaveAssets.validateContainerName('ubuntu')
        then:
        noExceptionThrown()

        when:
        WaveAssets.validateContainerName('ubuntu:latest')
        then:
        noExceptionThrown()

        when:
        WaveAssets.validateContainerName('quay.io/wtsicgp/nanoseq:3.3.0')
        then:
        noExceptionThrown()

        when:
        WaveAssets.validateContainerName('docker://quay.io/wtsicgp/nanoseq:3.3.0')
        then:
        thrown(IllegalArgumentException)
    }

}
