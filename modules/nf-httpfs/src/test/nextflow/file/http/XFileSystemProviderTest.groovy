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

package nextflow.file.http

import java.nio.file.Files

import com.github.tomakehurst.wiremock.junit.WireMockRule
import org.junit.Rule
import spock.lang.Specification
import spock.lang.Unroll

import static com.github.tomakehurst.wiremock.client.WireMock.*
/**
 * Created by emilio on 08/11/16.
 */
class XFileSystemProviderTest extends Specification {

    def "should return input stream from path"() {
        given:
        wireMockRule.stubFor(get(urlEqualTo('/index.html?query=123'))
            .willReturn(aResponse()
                .withStatus(200)
                .withBody('Hello world')))
        and:
        def fsp = new HttpFileSystemProvider()
        def uri = new URI("http://localhost:${wireMockRule.port()}/index.html?query=123")
        def path = fsp.getPath(uri)

        expect:
        path instanceof XPath
        path.toUri() == uri
        fsp.newInputStream(path).text == 'Hello world'
    }

    def "should read file attributes from map"() {
        given:
        def fs = new HttpFileSystemProvider()
        def attrMap = ['last-modified': ['Fri, 04 Nov 2016 21:50:34 GMT'], 'content-length': ['21729']]

        when:
        def attrs = fs.readHttpAttributes(attrMap)
        then:
        attrs.lastModifiedTime().toString() == '2016-11-04T21:50:34Z'
        attrs.size() == 21729

        when:
        attrs = fs.readHttpAttributes([:])
        then:
        attrs.lastModifiedTime() == null
        attrs.size() == -1
    }

    def "should read file attributes with german lang"() {
        given:
        def defLocale = Locale.getDefault(Locale.Category.FORMAT)
        // set german as current language
        def GERMAN = new Locale.Builder().setLanguage("de").setRegion("DE").build()
        Locale.setDefault(Locale.Category.FORMAT, GERMAN)
        def fs = new HttpFileSystemProvider()
        def attrMap = ['last-modified': ['Fri, 04 Nov 2016 21:50:34 GMT'], 'content-length': ['21729']]

        when:
        def attrs = fs.readHttpAttributes(attrMap)
        then:
        attrs.lastModifiedTime().toString() == '2016-11-04T21:50:34Z'
        attrs.size() == 21729

        cleanup:
        Locale.setDefault(Locale.Category.FORMAT, defLocale)
    }

    def "should read file attributes from HttpPath"() {
        given:
        wireMockRule.stubFor(get(urlEqualTo('/index.html'))
            .willReturn(aResponse()
                .withStatus(200)
                .withBody('Hello world')
                .withHeader('Content-Length', '11')
                .withHeader('Last-Modified', 'Fri, 04 Nov 2016 21:50:34 GMT')))
        and:
        def fsp = new HttpFileSystemProvider()
        def path = (XPath) fsp.getPath(new URI("http://localhost:${wireMockRule.port()}/index.html"))

        when:
        def attrs = fsp.readHttpAttributes(path)
        then:
        attrs.lastModifiedTime().toString() == '2016-11-04T21:50:34Z'
        attrs.size() == 11
    }

    def "should read file attributes from FtpPath"() {
        given:
        def fsp = new FtpFileSystemProvider()
        // FTP attributes are not fetched, so no connection is made to this host
        def path = (XPath) fsp.getPath(new URI('ftp://ftp.example.invalid/robots.txt'))

        when:
        def attrs = fsp.readHttpAttributes(path)
        then:
        attrs.lastModifiedTime() == null
        attrs.size() == -1
    }

    @Unroll
    def 'should get uri path'() {
        given:
        def provider = new HttpFileSystemProvider()

        when:
        def path = provider.getPath(new URI(PATH))
        then:
        path.toUri().toString() == EXPECTED

        where:
        PATH                             | EXPECTED
        'http://foo.com/this/that'       | 'http://foo.com/this/that'
        'http://FOO.com/this/that'       | 'http://foo.com/this/that'
        'http://MrXYZ@foo.com/this/that' | 'http://MrXYZ@foo.com/this/that'
        'http://MrXYZ@FOO.com/this/that' | 'http://MrXYZ@foo.com/this/that'
        'http://@FOO.com/this/that'      | 'http://@foo.com/this/that'
        'http://foo.com/this/that?foo=1' | 'http://foo.com/this/that?foo=1'
    }

    @Unroll
    def 'should encode user info'() {
        given:
        def provider = new HttpFileSystemProvider()
        expect:
        provider.auth(USER_INFO) == EXPECTED
        where:
        USER_INFO              | EXPECTED
        "foo:bar"              | "Basic ${'foo:bar'.bytes.encodeBase64()}"
        "x-oauth-bearer:12345" | "Bearer 12345"
    }

    @Rule
    WireMockRule wireMockRule = new WireMockRule(0)

    @Unroll
    def 'should follow a redirect when read a http file '() {
        given:
        def localhost = "http://localhost:${wireMockRule.port()}"
        wireMockRule.stubFor(get(urlEqualTo("/index.html"))
            .willReturn(aResponse()
                .withStatus(HTTP_CODE)
                .withHeader("Location", "${localhost}${REDIRECT_TO}")))

        wireMockRule.stubFor(get(urlEqualTo("/index2.html"))
            .willReturn(aResponse()
                .withStatus(HTTP_CODE)
                .withHeader("Location", "${localhost}/target.html")))

        wireMockRule.stubFor(get(urlEqualTo("/target.html"))
            .willReturn(aResponse()
                .withStatus(200)
                .withBody("""a
                 b
                 c
                 d
                 """)
                .withHeader("Content-Type", "text/html")
                .withHeader("Content-Length", "10")
                .withHeader("Last-Modified", "Fri, 04 Nov 2016 21:50:34 GMT")))

        and:
        def provider = new HttpFileSystemProvider()
        when:
        def path = provider.getPath(new URI("${localhost}/index.html"))
        then:
        path
        Files.size(path) == EXPECTED

        where:
        HTTP_CODE | REDIRECT_TO         | EXPECTED
        301       | "/target.html"      | 10
        301       | "/index2.html"      | 10

        302       | "/target.html"      | 10
        302       | "/index2.html"      | 10

        307       | "/target.html"      | 10
        307       | "/index2.html"      | 10

        308       | "/target.html"      | 10
        308       | "/index2.html"      | 10
    }

    def 'should fail on a redirect loop' () {
        given:
        def localhost = "http://localhost:${wireMockRule.port()}"
        wireMockRule.stubFor(get(urlEqualTo("/start.html"))
            .willReturn(aResponse()
                .withStatus(302)
                .withHeader("Location", "${localhost}/loop.html")))
        wireMockRule.stubFor(get(urlEqualTo("/loop.html"))
            .willReturn(aResponse()
                .withStatus(302)
                .withHeader("Location", "${localhost}/loop.html")))
        and:
        def provider = new HttpFileSystemProvider()
        def path = provider.getPath(new URI("${localhost}/start.html"))

        expect:
        !Files.exists(path)

        when:
        Files.size(path)
        then:
        def e = thrown(IOException)
        e.message == "Too many redirects (max 5) - origin: ${localhost}/start.html - last location: ${localhost}/loop.html"

        when:
        path.text
        then:
        e = thrown(IOException)
        e.message.startsWith('Too many redirects')
    }

    def 'should fail when http response is shorter than content length' () {
        given:
        def server = new ServerSocket(0, 0, InetAddress.getLoopbackAddress())
        Thread.startDaemon {
            server.accept().withCloseable { socket ->
                def reader = new BufferedReader(new InputStreamReader(socket.inputStream))
                while( reader.readLine() ) {}
                socket.outputStream << 'HTTP/1.1 200 OK\r\nContent-Length: 10\r\nConnection: close\r\n\r\nHello'
            }
        }
        and:
        def fsp = new HttpFileSystemProvider()
        def path = fsp.getPath(new URI('http', null, server.inetAddress.hostAddress, server.localPort, '/data.txt', null, null))

        when:
        def stream = fsp.newInputStream(path)
        then:
        stream instanceof FixedInputStream

        when:
        stream.text
        then:
        thrown(IOException)

        cleanup:
        stream?.close()
        server.close()
    }

    def 'should retry and then fail when the server does not respond' () {
        given:
        def accepted = new java.util.concurrent.atomic.AtomicInteger()
        def server = new ServerSocket(0, 0, InetAddress.getLoopbackAddress())
        Thread.startDaemon {
            // accept the connections and never send a response
            def sockets = []
            while( !server.isClosed() ) {
                try { sockets << server.accept(); accepted.incrementAndGet() }
                catch( IOException e ) { break }
            }
        }
        and:
        XFileSystemConfig.reset(new XFileSystemConfig([NXF_HTTPCLIENT_READ_TIMEOUT: '200ms', NXF_HTTPFS_MAX_ATTEMPTS: '2', NXF_HTTPFS_DELAY: '10']))
        def fsp = new HttpFileSystemProvider()
        def path = fsp.getPath(new URI('http', null, server.inetAddress.hostAddress, server.localPort, '/data.txt', null, null))

        when:
        Files.size(path)
        then:
        thrown(SocketTimeoutException)
        and:
        accepted.get() == 3

        cleanup:
        server.close()
        XFileSystemConfig.reset()
    }

    def 'should normalize location' () {
        given:
        def provider = new HttpFileSystemProvider()

        expect:
        provider.absLocation(LOCATION, new URL(TARGET)) == EXPECTED

        where:
        LOCATION                | TARGET                    | EXPECTED
        'https://this/that'     | 'http://foo.com:123'      | 'https://this/that'
        '/'                     | 'http://foo.com:123'      | 'http://foo.com:123/'
        '/this/that'            | 'http://foo.com:123'      | 'http://foo.com:123/this/that'
        '/this/that'            | 'http://foo.com:123/abc'  | 'http://foo.com:123/this/that'
        'this/that'             | 'http://foo.com:123/abc'  | 'http://foo.com:123/this/that'

    }
}
