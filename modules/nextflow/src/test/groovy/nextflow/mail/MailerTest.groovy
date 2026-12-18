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

package nextflow.mail

import java.nio.file.Files
import java.nio.file.Path
import javax.mail.Message
import javax.mail.MessagingException
import javax.mail.internet.InternetAddress
import javax.mail.internet.MimeMessage
import javax.mail.internet.MimeMultipart

import nextflow.SysEnv
import org.subethamail.wiser.Wiser
import spock.lang.Specification
import spock.lang.Unroll
import spock.util.environment.RestoreSystemProperties
import test.TestHelper

class MailerTest extends Specification {


    def 'should return config properties'() {
        when:
        def SMTP = [host: 'google.com', port: '808', user: 'foo', password: 'bar']
        def mailer = new Mailer( [smtp: SMTP, other: 1] )
        def props = mailer.createProps()

        then:
        props.get('mail.smtp.user') == 'foo'
        props.get('mail.smtp.password') == 'bar'
        props.get('mail.smtp.host') == 'google.com'
        props.get('mail.smtp.port') == '808'
        !props.containsKey('mail.other')

    }

    def 'should set default smtp timeouts' () {
        when:
        def props = new Mailer( [smtp: [host: 'gmail.com']] ).createProps()
        then:
        props.'mail.smtp.connectiontimeout' == '30000'
        props.'mail.smtp.timeout' == '30000'
        props.'mail.smtp.writetimeout' == '30000'

        when:
        props = new Mailer( [smtp: [host: 'gmail.com', connectiontimeout: 5000, timeout: 1000]] ).createProps()
        then:
        props.'mail.smtp.connectiontimeout' == '5000'
        props.'mail.smtp.timeout' == '1000'
        props.'mail.smtp.writetimeout' == '30000'

        when:
        props = new Mailer( [:] ).createProps()
        then:
        props.isEmpty()
    }

    @RestoreSystemProperties
    def 'should configure proxy setting' () {

        given:
        System.setProperty('http.proxyHost', 'foo.com')
        System.setProperty('http.proxyPort', '8000')

        def mailer = new Mailer( [smtp: [host: 'gmail.com', port: 25, user:'yo']] )

        when:
        def props = mailer.createProps()
        then:
        props.'mail.smtp.host' == 'gmail.com'
        props.'mail.smtp.port' == '25'
        props.'mail.smtp.user' == 'yo'
        props.'mail.smtp.proxy.host' == 'foo.com'
        props.'mail.smtp.proxy.port' == '8000'
        props.'mail.transport.protocol' == 'smtp'
    }

    @RestoreSystemProperties
    def 'should not override configured proxy setting' () {

        given:
        System.setProperty('http.proxyHost', 'foo.com')
        System.setProperty('http.proxyPort', '8000')

        def mailer = new Mailer( [smtp: [host: 'gmail.com', proxy: [host: 'bar.com', port: 9000]]] )

        when:
        def props = mailer.createProps()
        then:
        props.'mail.smtp.proxy.host' == 'bar.com'
        props.'mail.smtp.proxy.port' == '9000'
    }

    @RestoreSystemProperties
    def 'should configure proxy setting without a proxy port' () {

        given:
        System.setProperty('http.proxyHost', 'foo.com')
        System.clearProperty('http.proxyPort')

        def mailer = new Mailer( [smtp: [host: 'gmail.com']] )

        when:
        def props = mailer.createProps()
        then:
        props.'mail.smtp.proxy.host' == 'foo.com'
        !props.containsKey('mail.smtp.proxy.port')
    }


    /**
     * Fake SMTP server that accepts connections, optionally replies up to
     * the DATA command, and then stops reading or replying
     */
    static class StalledSmtpServer implements Closeable {
        final ServerSocket server = new ServerSocket(0)
        final List<Socket> clients = []

        StalledSmtpServer(boolean greet) {
            Thread.startDaemon {
                while( !server.closed ) {
                    final socket = server.accept()
                    clients << socket
                    if( greet )
                        Thread.startDaemon { converse(socket) }
                }
            }
        }

        int getPort() { server.localPort }

        private void converse(Socket socket) {
            final reader = socket.inputStream.newReader()
            final writer = socket.outputStream.newWriter()
            final reply = { String line -> writer.write(line + '\r\n'); writer.flush() }
            reply('220 localhost ESMTP')
            String line
            while( (line = reader.readLine()) != null ) {
                if( line.startsWith('DATA') ) {
                    reply('354 go ahead')
                    return
                }
                reply('250 OK')
            }
        }

        @Override
        void close() {
            server.close()
            clients*.close()
        }
    }

    /**
     * Send a mail on a separate thread, since a blocked socket read or write
     * can't be interrupted, and return the error, if any
     */
    static Throwable sendWithDeadline(Mailer mailer, Map mail) {
        Throwable error = null
        final thread = Thread.startDaemon {
            try { mailer.send(mail) }
            catch( Throwable e ) { error = e }
        }
        thread.join(15_000)
        return thread.alive ? new AssertionError('Mail send still blocked after 15 seconds') : error
    }

    def 'should time out when the smtp server does not reply' () {
        given:
        def server = new StalledSmtpServer(false)
        def mailer = new Mailer([smtp: [host: 'localhost', port: server.port, timeout: 1000]])
        def mail = [to: 'you@nextflow.io', from: 'me@nextflow.io', subject: 'Hello', body: 'Hi']

        expect:
        sendWithDeadline(mailer, mail) instanceof MessagingException

        cleanup:
        server?.close()
    }

    def 'should time out when the smtp server stops reading' () {
        given:
        def server = new StalledSmtpServer(true)
        def mailer = new Mailer([smtp: [host: 'localhost', port: server.port, timeout: 1000, writetimeout: 1000]])
        // large enough to fill the socket buffers once the server stops reading
        def body = 'x' * (32 * 1024 * 1024)
        def mail = [to: 'you@nextflow.io', from: 'me@nextflow.io', subject: 'Hello', body: body, type: 'text/plain']

        expect:
        sendWithDeadline(mailer, mail) instanceof MessagingException

        cleanup:
        server?.close()
    }

    def "sending mails using javamail"() {

        given:
        def PORT = TestHelper.rndServerPort()
        def USER = 'foo'
        def PASSWORD = 'secret'
        def server = new Wiser(PORT)
        server.start()

        def SMTP = [ host: 'localhost', port: PORT, user: USER, password: PASSWORD]
        def mailer = new Mailer([smtp: SMTP])

        String TO = "receiver@nextflow.io"
        String FROM = 'paolo@gmail.com'
        String SUBJECT = "Sending test"
        String CONTENT = "This content should be sent by the user."

        when:
        def mail = [
                to: TO,
                from: FROM,
                subject: SUBJECT,
                body: CONTENT
        ]

        mailer.send(mail)

        then:
        server.getMessages().size()==1
        Message message = server.getMessages().get(0).getMimeMessage()
        message.from == [new InternetAddress(FROM)]
        message.allRecipients.contains(new InternetAddress(TO))
        message.subject == SUBJECT
        message.getContent() instanceof MimeMultipart
        (message.getContent() as MimeMultipart).getContentType().startsWith('multipart/related')

        cleanup:
        server?.stop()
    }

    def "sending mails using java with attachment"() {

        given:
        def PORT = TestHelper.rndServerPort()
        def USER = 'foo'
        def PASSWORD = 'secret'
        def server = new Wiser(PORT)
        server.start()

        def SMTP = [ host: '127.0.0.1', port: PORT, user: USER, password: PASSWORD]
        def mailer = new Mailer([smtp: SMTP])

        String TO = "receiver@gmail.com"
        String FROM = 'paolo@nextflow.io'
        String SUBJECT = "Sending test"
        String CONTENT = "This content should be sent by the user."
        Path ATTACH = Files.createTempFile('test', null)
        ATTACH.text = 'This is the file attachment content'

        when:
        def mail = [
                from: FROM,
                to: TO,
                subject: SUBJECT,
                body: CONTENT,
                attach: ATTACH
        ]

        mailer.send(mail)

        then:
        server.getMessages().size()==1
        Message message = server.getMessages().get(0).getMimeMessage()
        message.from == [new InternetAddress(FROM)]
        message.allRecipients.contains(new InternetAddress(TO))
        message.subject == SUBJECT
        (message.getContent() as MimeMultipart).getCount() == 2

        cleanup:
        ATTACH?.delete()
        server?.stop()
    }


    def 'should send with java' () {

        given:
        def mailer = Spy(new Mailer([smtp: [host:'foo.com'] ]))
        def MSG = Mock(MimeMessage)
        def mail = new Mail()
        def provider = Spy(new JavaMailProvider())

        when:
        mailer.send(mail)
        then:
        0 * mailer.getSysMailer() >> null
        1 * mailer.provider() >> provider
        1 * mailer.createMimeMessage(mail) >> MSG
        1 * provider.send(MSG, mailer) >> { }

    }

    def 'should send mail with sendmail command' () {
        given:
        def mailer = Spy(Mailer)
        def MSG = Mock(MimeMessage)
        def mail = new Mail()
        and:
        def provider = Spy(new SendMailProvider())

        when:
        mailer.send(mail)
        then:
        1 * mailer.provider() >> provider
        1 * mailer.createMimeMessage(mail) >> MSG
        1 * provider.send(MSG, mailer) >> { }
    }

    def 'should throw an exception' () {
        given:
        def mailer = Spy(Mailer)
        def mail = new Mail()
        when:
        mailer.send(mail)
        then:
        1 * mailer.getSysMailer() >> 'foo'
        thrown(IllegalArgumentException)
    }

    def 'should send mail with mail command' () {
        given:
        def mailer = Spy(Mailer)
        def MSG = Mock(MimeMessage)
        def mail = new Mail()
        and:
        def provider = Spy(new SimpleMailProvider())
        when:
        mailer.send(mail)
        then:
        1 * mailer.provider() >> provider
        1 * mailer.createTextMessage(mail) >> MSG
        1 * provider.send(MSG, mailer) >> { }
    }


    def 'should create mime message' () {

        given:
        MimeMessage msg
        Mail mail

        when:
        mail = new Mail(from:'foo@gmail.com')
        msg = new Mailer([from:'fallback@hotmail.com']).createMimeMessage(mail)
        then:
        msg.getFrom().size()==1
        msg.getFrom()[0].toString() == 'foo@gmail.com'

        when:
        mail = new Mail()
        msg = new Mailer([from:'fallback@hotmail.com']).createMimeMessage(mail)
        then:
        msg.getFrom().size()==1
        msg.getFrom()[0].toString() == 'fallback@hotmail.com'

        when:
        mail = new Mail(from:'one@gmail.com, two@google.com')
        msg = new Mailer().createMimeMessage(mail)
        then:
        msg.getFrom().size()==2
        msg.getFrom()[0].toString() == 'one@gmail.com'
        msg.getFrom()[1].toString() == 'two@google.com'

        when:
        mail = new Mail(to:'foo@gmail.com, bar@google.com')
        msg = new Mailer().createMimeMessage(mail)
        then:
        msg.getRecipients(Message.RecipientType.TO).size()==2
        msg.getRecipients(Message.RecipientType.TO)[0].toString() == 'foo@gmail.com'
        msg.getRecipients(Message.RecipientType.TO)[1].toString() == 'bar@google.com'

        when:
        mail = new Mail(cc:'foo@gmail.com, bar@google.com')
        msg = new Mailer().createMimeMessage(mail)
        then:
        msg.getRecipients(Message.RecipientType.CC).size()==2
        msg.getRecipients(Message.RecipientType.CC)[0].toString() == 'foo@gmail.com'
        msg.getRecipients(Message.RecipientType.CC)[1].toString() == 'bar@google.com'

        when:
        mail = new Mail(bcc:'one@gmail.com, two@google.com')
        msg = new Mailer().createMimeMessage(mail)
        then:
        msg.getRecipients(Message.RecipientType.BCC).size()==2
        msg.getRecipients(Message.RecipientType.BCC)[0].toString() == 'one@gmail.com'
        msg.getRecipients(Message.RecipientType.BCC)[1].toString() == 'two@google.com'

        when:
        mail = new Mail(subject: 'this is a test', body: 'Ciao mondo')
        msg = new Mailer().createMimeMessage(mail)
        then:
        msg.getSubject() == 'this is a test'
        msg.getContent() instanceof MimeMultipart
        msg.getContent().getCount() == 1
        msg.getContentType().startsWith('text/plain')
        msg.getContent().getBodyPart(0).getContent().getCount() == 1
        msg.getContent().getBodyPart(0).getContent().getBodyPart(0).getContent() == 'Ciao mondo'

    }


    def 'should fetch config properties' () {

        given:
        SysEnv.push(NXF_SMTP_USER: 'jim', NXF_SMTP_PASSWORD: 'secret', NXF_SMTP_HOST: 'g.com', NXF_SMTP_PORT: '864')
        and:
        def SMTP = [host:'hola.com', user:'foo', password: 'bar', port: 234]
        Mailer mailer

        when:
        mailer = new Mailer([smtp: SMTP])
        then:
        mailer.host == 'hola.com'
        mailer.user == 'foo'
        mailer.password == 'bar'
        mailer.port == 234

        when:
        mailer = new Mailer([smtp: [host: 'local', port: '999']])
        then:
        mailer.host == 'local'
        mailer.port == 999
        mailer.user == 'jim'
        mailer.password == 'secret'

        when:
        mailer = new Mailer([:])
        then:
        mailer.host == 'g.com'
        mailer.port == 864
        mailer.user == 'jim'
        mailer.password == 'secret'

        cleanup:
        SysEnv.pop()
    }

    def 'should config the mailer' () {

        given:
        def CFG = '''
            mail {
              from = 'paolo@nf.com'
              subject = 'nextflow notification'

              smtp.host = 'foo.com'
              smtp.port = '43'
              smtp.user = 'jim'
              smtp.password = 'yo'
            }
            '''

        when:
        def mailer = new Mailer()
        mailer.config = new ConfigSlurper().parse(CFG).mail
        then:
        mailer.getUser() == 'jim'
        mailer.getPassword() == 'yo'
        mailer.getPort() == 43
        mailer.getHost() == 'foo.com'

    }


    def 'should capture send params' () {

        given:
        def mailer = Spy(Mailer)

        when:
        mailer.send {
            to 'paolo@dot.com'
            from 'yo@dot.com'
            subject 'This is a test'
            body 'Hello there'
        }

        then:
        1 * mailer.send(Mail.of([to: 'paolo@dot.com', from:'yo@dot.com', subject: 'This is a test', body: 'Hello there'])) >> { }

    }


    def 'should strip html tags'  () {

        given:
        def mailer = new Mailer()

        expect:
        mailer.stripHtml('Hello') == 'Hello'
        mailer.stripHtml('1 < 10 > 5') == '1 < 10 > 5'
        mailer.stripHtml('<h1>1 < 5</h1>') == '1 < 5'
        mailer.stripHtml('<h1>Big title</h1><p>Hello <b>world</b></p>') == 'Big title\nHello world'
        mailer.stripHtml('line1<br>line2<BR/>line3') == 'line1\nline2\nline3'
        mailer.stripHtml('<style>p{color:red}</style><script>x = 1 < 2</script><p>text</p>') == '\ntext'
        mailer.stripHtml('<p>Tom &amp; Jerry &lt;b&gt; &#39;q&#39; &#x2713; &mdash; &unknown;</p>') == "\nTom & Jerry <b> 'q' \u2713 \u2014 &unknown;"
        mailer.stripHtml('<a href="http://x?a=1&amp;b=2">link</a> x<y') == 'link x<y'
    }


    def 'should capture multiline body' () {

        given:
        def mailer = Spy(Mailer)
        def BODY = '''
            multiline
            mail
            content
            '''

        when:
        mailer.send {
            to 'you@dot.com'
            subject 'foo'
            BODY
        }

        then:
        1 * mailer.send(Mail.of([to: 'you@dot.com', subject: 'foo', body: BODY])) >> { }

    }

    def 'should guess html content' () {

        given:
        def mailer = new Mailer()

        expect:
        !mailer.guessHtml('Hello')
        !mailer.guessHtml('1 < 10 > 5')
        mailer.guessHtml('<h1>1 < 5</h1>')
        mailer.guessHtml('1<br/>2')
        mailer.guessHtml('<h1>Big title</h1><p>Hello<br>world</p>')
    }

    @Unroll
    def 'should guess mime type' () {

        given:
        def mailer = new Mailer()

        expect:
        mailer.guessMimeType(str) == type

        where:
        type            | str
        'text/plain'    | 'Hello'
        'text/plain'    | '1 < 10 > 5'
        'text/html'     | '<h1>1 < 5</h1>'
        'text/html'     | '1<br/>2'
        'text/html'     | '<h1>Big title</h1><p>Hello <b>world</b></p>'

    }

    def 'should not render the environment' () {
        given:
        def obj = new Mailer([smtp: [host: 'localhost']])
        obj.@env = [FAKE_SECRET: 's3cr3t-canary']

        expect:
        obj.toString() == 'Mailer'
        !"$obj".contains('s3cr3t-canary')
    }

}
