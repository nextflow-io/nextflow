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

package nextflow.cloud.google

import java.nio.file.Files
import java.nio.file.Path

import nextflow.Session
import nextflow.exception.AbortOperationException
import spock.lang.Specification
import spock.lang.TempDir

class GoogleOptsTest extends Specification {

    static final String EXTERNAL_ACCOUNT_CREDS = '''\
        {
          "type": "external_account",
          "audience": "//iam.googleapis.com/projects/000000000000/locations/global/workloadIdentityPools/my-pool/providers/my-provider",
          "subject_token_type": "urn:ietf:params:oauth:token-type:jwt",
          "token_url": "https://sts.googleapis.com/v1/token",
          "service_account_impersonation_url": "https://iamcredentials.googleapis.com/v1/projects/-/serviceAccounts/my-sa@my-project.iam.gserviceaccount.com:generateAccessToken",
          "credential_source": {
            "file": "/path/to/token"
          }
        }
        '''.stripIndent()

    @TempDir
    Path tempDir

    Map<String,String> savedEnv

    def setup() {
        savedEnv = GoogleOpts.env
    }

    def cleanup() {
        GoogleOpts.env = savedEnv
    }

    private Path credsFile(String content) {
        final file = tempDir.resolve('creds.json')
        Files.writeString(file, content)
        GoogleOpts.env = [GOOGLE_APPLICATION_CREDENTIALS: file.toString()]
        return file
    }

    private Session session(Map config) {
        return Mock(Session) { getConfig() >> config }
    }

    def 'should use the configured project when the credentials file has no project id' () {
        given:
        def file = credsFile(EXTERNAL_ACCOUNT_CREDS)

        when:
        def opts = GoogleOpts.create(session(google: [project: 'my-project']))

        then:
        opts.projectId == 'my-project'
        opts.@credsFile == file.toFile()
    }

    def 'should report a missing project id when neither the credentials file nor the config has one' () {
        given:
        credsFile(EXTERNAL_ACCOUNT_CREDS)

        when:
        GoogleOpts.create(session([:]))

        then:
        def e = thrown(AbortOperationException)
        e.message.startsWith('Missing Google project Id')
        !e.message.contains('corrupted')
    }

    def 'should report a corrupted credentials file when it has no project id and is not a usable credential' () {
        given:
        def file = credsFile('{}')

        when:
        GoogleOpts.create(session(google: [project: 'my-project']))

        then:
        def e = thrown(AbortOperationException)
        e.message == "Invalid or corrupted Google credentials file: $file"
    }

    def 'should use the project id in the credentials file when the config has none' () {
        given:
        def file = credsFile('{"type": "service_account", "project_id": "creds-project"}')

        when:
        def opts = GoogleOpts.create(session([:]))

        then:
        opts.projectId == 'creds-project'
        opts.@credsFile == file.toFile()
    }

    def 'should fail when the configured project does not match the credentials file' () {
        given:
        credsFile('{"type": "service_account", "project_id": "creds-project"}')

        when:
        GoogleOpts.create(session(google: [project: 'my-project']))

        then:
        def e = thrown(AbortOperationException)
        e.message.contains('does not match')
    }

    def 'should report a corrupted credentials file when it is not valid JSON' () {
        given:
        def file = credsFile('this is not json')

        when:
        GoogleOpts.create(session(google: [project: 'my-project']))

        then:
        def e = thrown(AbortOperationException)
        e.message == "Invalid or corrupted Google credentials file: $file"
    }

}
