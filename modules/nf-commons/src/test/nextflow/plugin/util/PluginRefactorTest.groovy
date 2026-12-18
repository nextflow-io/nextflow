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

package nextflow.plugin.util

import java.nio.file.Files

import nextflow.exception.AbortOperationException
import spock.lang.Specification
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class PluginRefactorTest extends Specification {


    def "should normalize strings into PascalCase class names"() {
        given:
        def refactor = new PluginRefactor()
        expect:
        refactor.normalizeToClassName(INPUT) == EXPECTED

        where:
        INPUT                           || EXPECTED
        "  my-cool_class name!  "       || "MyCoolClassName"
        "acme's #1 utility!"            || "AcmeS1Utility"
        "hello_world"                   || "HelloWorld"
        "123 start here"                || "123StartHere"
        "   mixed---separators___"      || "MixedSeparators"
        "alreadyPascalCase"             || "AlreadyPascalCase"
        "foo-plugin"                    || "Foo"
        "nf-hello"                      || "Hello"
        "nf-my-plugin"                  || "My"
        "NfHelloWorld"                  || "HelloWorld"
        "my-nf-plugin"                  || "MyNf"
    }

    def "should normalize strings into kebab-case names"() {
        given:
        def refactor = new PluginRefactor()
        expect:
        refactor.normalizeToKebabCase(INPUT) == EXPECTED

        where:
        INPUT                           || EXPECTED
        "MyCoolClassName"               || "my-cool-class-name"
        "my-cool_class name!"           || "my-cool-class-name"
        "acme's #1 utility!"            || "acme-s-1-utility"
        "hello_world"                   || "hello-world"
        "123 start here"                || "123-start-here"
        "Mixed---separators___"         || "mixed-separators"
        "AlreadyKebab-Case"             || "already-kebab-case"
        "CamelCaseInput"                || "camel-case-input"
        "HTMLParserUtility"             || "html-parser-utility"
    }


    def "should normalize strings into valid Java package name segments"() {
        given:
        def refactor = new PluginRefactor()
        expect:
        refactor.normalizeToPackageNameSegment(INPUT) == EXPECTED

        where:
        INPUT                   || EXPECTED
        "Acme Tools!"           || "acmetools"
        "123-Utility"           || "utility"
        "com.example"           || "comexample"
        "__System_Core__"       || "systemcore"
        "1st-Package"           || "stpackage"
        "My.App.Service"        || "myappservice"
        "!@#\$%^&*()"           || null
        ""                      || null
    }

    def "should split the namespace from the plugin name"() {
        when:
        def refactor = new PluginRefactor().withPluginName('myorg/nf-foo')
        then:
        refactor.namespace == 'myorg'
        refactor.pluginName == 'nf-foo'
        and:
        new PluginRefactor().withPluginName('nf-foo').namespace == null
        new PluginRefactor().withPluginName('abc/nf-foo').namespace == 'abc'
    }

    def "should reject an invalid namespace"() {
        when:
        new PluginRefactor().withPluginName(NAME)
        then:
        thrown(AbortOperationException)

        where:
        NAME << ['/nf-foo', 'MyOrg/nf-foo', 'my_org/nf-foo', 'a/nf-foo', 'ab/nf-foo', '-org/nf-foo', 'myorg/nf/foo']
    }

    def "should write the namespace in build.gradle"() {
        given:
        def dir = Files.createTempDirectory('test').toFile()
        new File(dir, 'settings.gradle').text = "rootProject.name = 'nf-plugin-template'\n"
        new File(dir, 'build.gradle').text = "nextflowPlugin {\n    nextflowVersion = '25.10.0'\n\n    provider = 'provider-name'\n}\n"
        new File(dir, 'README.md').text = "# nf-plugin-template\n\nplugins { id 'nf-plugin-template@0.1.0' }\ninclude { sayHello } from 'plugin/nf-plugin-template'\n"
        new File(dir, 'src/main/groovy/acme').mkdirs()
        new File(dir, 'src/test/groovy/acme').mkdirs()
        def refactor = new PluginRefactor().withPluginName('myorg/nf-foo').withProviderName('Myorg').withPluginDir(dir)

        when:
        refactor.apply()
        then:
        new File(dir, 'build.gradle').text == "nextflowPlugin {\n    nextflowVersion = '25.10.0'\n\n    namespace = 'myorg'\n    provider = 'Myorg'\n}\n"
        new File(dir, 'settings.gradle').text == "rootProject.name = 'nf-foo'\n"
        new File(dir, 'README.md').text == "# myorg/nf-foo\n\nplugins { id 'myorg/nf-foo@0.1.0' }\ninclude { sayHello } from 'plugin/myorg/nf-foo'\n"

        cleanup:
        dir?.deleteDir()
    }

    def "should use the full ID only for the template name in the README"() {
        given:
        def dir = Files.createTempDirectory('test').toFile()
        new File(dir, 'settings.gradle').text = "rootProject.name = 'nf-plugin-template'\n"
        new File(dir, 'build.gradle').text = "nextflowPlugin {\n    provider = 'provider-name'\n}\n"
        new File(dir, 'README.md').text = "See https://www.nextflow.io/docs\n\nnextflow run hello -plugins nf-plugin-template@0.1.0\n"
        new File(dir, 'src/main/groovy/acme').mkdirs()
        new File(dir, 'src/test/groovy/acme').mkdirs()
        def refactor = new PluginRefactor().withPluginName('acme/hello').withProviderName('Myorg').withPluginDir(dir)

        when:
        refactor.apply()
        then:
        new File(dir, 'build.gradle').text == "nextflowPlugin {\n    namespace = 'acme'\n    provider = 'Myorg'\n}\n"
        new File(dir, 'README.md').text == "See https://www.nextflow.io/docs\n\nnextflow run hello -plugins acme/hello@0.1.0\n"

        cleanup:
        dir?.deleteDir()
    }

    def "should stop before any change when build.gradle has no provider line"() {
        given:
        def dir = Files.createTempDirectory('test').toFile()
        new File(dir, 'settings.gradle').text = "rootProject.name = 'nf-plugin-template'\n"
        new File(dir, 'build.gradle').text = "nextflowPlugin {\n}\n"
        new File(dir, 'src/main/groovy/acme').mkdirs()
        def refactor = new PluginRefactor().withPluginName('myorg/nf-foo').withProviderName('Myorg').withPluginDir(dir)

        when:
        refactor.apply()
        then:
        thrown(AbortOperationException)
        new File(dir, 'src/main/groovy/acme').exists()

        cleanup:
        dir?.deleteDir()
    }
}
