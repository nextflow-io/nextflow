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

package nextflow.processor

import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.util.concurrent.ExecutorService

import com.google.common.hash.HashCode
import groovyx.gpars.agent.Agent
import nextflow.Session
import nextflow.cache.CacheDB
import nextflow.trace.TraceRecord
import nextflow.exception.IllegalArityException
import nextflow.exception.NodeTerminationException
import nextflow.exception.ProcessFailedException
import nextflow.exception.ProcessEvalException
import nextflow.exception.ProcessException
import nextflow.exception.ProcessUnrecoverableException
import nextflow.executor.Executor
import nextflow.executor.NopeExecutor
import nextflow.file.FileHolder
import nextflow.file.FilePorter
import nextflow.script.BaseScript
import nextflow.script.BodyDef
import nextflow.script.ProcessConfig
import nextflow.script.ProcessConfigV1
import nextflow.script.ProcessConfigV2
import nextflow.script.ScriptBinding
import nextflow.script.ScriptMeta
import nextflow.script.ScriptType
import nextflow.script.bundle.ResourcesBundle
import nextflow.script.params.FileInParam
import nextflow.script.params.v2.ProcessFileInput
import nextflow.script.params.v2.ProcessInput
import nextflow.script.types.Tuple
import nextflow.util.ArrayBag
import nextflow.util.CacheHelper
import nextflow.util.MemoryUnit
import nextflow.util.RecordMap
import spock.lang.Specification
import spock.lang.Unroll
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class TaskProcessorTest extends Specification {

    def createProcessor(String name, Session session) {
        return new DummyProcessor(name, session, Mock(BaseScript), new ProcessConfig([:]))
    }

    static class DummyProcessor extends TaskProcessor {

        DummyProcessor(String name, Session session, BaseScript script, ProcessConfig config) {
            super(name, new NopeExecutor(session: session), session, script, config, new BodyDef({}, '..'))
        }

        @Override
        protected void createOperator() { }
    }

    /** A task hashable by the default {@link TaskHasher} without touching the file system. */
    private TaskRun hashableTask() {
        def session = Mock(Session) {
            getUniqueId() >> UUID.fromString('b69b6eeb-b332-4d2c-9957-c291b15f498c')
            getBinEntries() >> [:]
        }
        def processor = Mock(TaskProcessor) {
            getName() >> 'hello'
            getSession() >> session
            getConfig() >> Mock(ProcessConfig)
            getOwnerScript() >> Mock(BaseScript) { getBinding() >> new ScriptBinding() }
        }
        return Mock(TaskRun) {
            getSource() >> 'hello world'
            isContainerEnabled() >> false
            getConfig() >> Mock(TaskConfig)
            getProcessor() >> processor
            getGlobalVars(_) >> [:]
            getVariableNames() >> ([] as Set)
        }
    }

    def 'uses the hasher of the first TaskHasherFactory that answers, and TaskHasher when all abstain'() {
        given:
        def processor = new TaskProcessor(session: Mock(Session), executor: Mock(Executor))
        def task = hashableTask()
        def custom = Mock(TaskHasher)
        def abstaining = Mock(TaskHasherFactory) { create(_) >> null }
        def answering = Mock(TaskHasherFactory) { create(task) >> custom }

        when: 'factories are asked in order; the first non-null answer wins'
        processor.hasherFactories = [abstaining, answering]
        then:
        processor.createTaskHasher(task).is(custom)

        when: 'every factory abstains'
        processor.hasherFactories = [abstaining]
        def hasher = processor.createTaskHasher(task)
        then: 'the default hasher is used'
        hasher.getClass() == TaskHasher

        when: 'no factory is registered at all'
        processor.hasherFactories = []
        then:
        processor.createTaskHasher(task).getClass() == TaskHasher
    }

    def 'resolves the hasher factories lazily and defaults to TaskHasher when none is registered'() {
        given: 'a processor that has not hashed anything yet, in a JVM with no plugin system initialised'
        def processor = new TaskProcessor(session: Mock(Session), executor: Mock(Executor))
        def task = hashableTask()

        expect:
        processor.hasherFactories == null

        when:
        def hasher = processor.createTaskHasher(task)
        then: 'the registry was consulted once and yielded the default'
        processor.hasherFactories != null
        hasher.getClass() == TaskHasher
    }


    def 'should evaluate environment variables'() {

        setup:
        def home = Files.createTempDirectory('test')
        def binFolder = home.resolve('bin')
        binFolder.mkdirs()

        when:
        def session = new Session([env: [X:"1", Y:"2", Z:null, W:'']])
        session.setBaseDir(home)
        def processor = createProcessor('task1', session)
        def builder = new ProcessBuilder()
        builder.environment().putAll( processor.getProcessEnvironment() )
        then:
        noExceptionThrown()
        builder.environment().X == '1'
        builder.environment().Y == '2'
        builder.environment().PATH == "\$PATH:${binFolder.toString()}"
        !builder.environment().containsKey('Z')
        // explicit empty-string values are retained (unlike null values) -- see #5722
        builder.environment().W == ''

        when:
        session = new Session([env: [X:"1", Y:"2", PATH:'/some']])
        session.setBaseDir(home)
        processor = createProcessor('task1', session)
        builder = new ProcessBuilder()
        builder.environment().putAll( processor.getProcessEnvironment() )
        then:
        noExceptionThrown()
        builder.environment().X == '1'
        builder.environment().Y == '2'
        builder.environment().PATH == "/some:${binFolder.toString()}"

        cleanup:
        home.deleteDir()

    }

    @Unroll
    def 'should resolve module bundle for entry script when running as module #desc' () {
        given:
        def folder = Files.createTempDirectory('test')
        def mod = folder.resolve('mod1'); mod.mkdir()
        def bin = mod.resolve('resources/usr/bin'); bin.mkdirs()
        def scriptPath = mod.resolve('main.nf'); Files.createFile(scriptPath)
        Files.createFile(bin.resolve('echo.sh'))
        and:
        def script = Mock(BaseScript)
        def meta = Mock(ScriptMeta) {
            getScriptPath() >> scriptPath
            isModule() >> IS_MODULE
            getModuleBundle() >> ResourcesBundle.scan(mod.resolve('resources'))
        }
        and:
        def session = Mock(Session) {
            getConfig() >> [:]
            isModuleRun() >> IS_MODULE_RUN
        }
        def executor = Mock(Executor) {}
        def processor = Spy(TaskProcessor, constructorArgs: [[session:session, executor:executor]])
        processor.getOwnerScript() >> script

        and:
        ScriptMeta.REGISTRY.put(script, meta)

        when:
        def bundle = processor.getModuleBundle()

        then:
        (bundle != null) == EXPECTED

        cleanup:
        ScriptMeta.reset()
        folder?.deleteDir()

        where:
        desc                                | IS_MODULE | IS_MODULE_RUN | EXPECTED
        '(included module)'                 | true      | false         | true
        '(nextflow module run entry)'       | false     | true          | true
        '(plain entry, no module run flag)' | false     | false         | false
    }

    @Unroll
    def 'should add module bin paths to task env' () {
        given:
        def session = Mock(Session) { getConfig() >> [:] }
        def executor = Mock(Executor) { getBinDir() >> Path.of('/project/bin')}
        and:
        TaskProcessor processor = Spy(TaskProcessor, constructorArgs: [[session:session, executor:executor]])
        and:
        when:
        def result = processor.getProcessEnvironment()
        then:
        session.enableModuleBinaries() >> MODULE_BIN
        processor.getModuleBundle() >> Mock(ResourcesBundle)  { getBinDirs() >> [Path.of('/foo'), Path.of('/bar')] }
        processor.isLocalWorkDir() >> LOCAL
        and:
        result == EXPECTED

        where:
        LOCAL   | MODULE_BIN    | EXPECTED
        false   | false         | [:]
        true    | false         | [PATH:'$PATH:/project/bin']
        true    | true          | [PATH:'$PATH:/foo:/bar:/project/bin']
    }

    def 'should fetch interpreter from shebang line'() {

        when:
        def script =
            '''
            #!/bin/perl
            do this
            do that
            '''
        def i = TaskProcessor.fetchInterpreter(script.stripIndent().trim())
        then:
        i == '/bin/perl'

        when:
        i = TaskProcessor.fetchInterpreter('do this')
        then:
        i == null
    }

    def 'should stage path'() {

        when:
        def p1 = Paths.get('/home/data/source.file')
        def path = FileHolder.get(p1, 'target.file')

        then:
        path.storePath == p1
        path.stageName == 'target.file'

    }


    def 'should return task hash log'() {

        when:
        def h = CacheHelper.hasher('x').hash()
        def task = new TaskRun(hash:h)
        then:
        task.getHashLog() == '76/9f897d'

    }

    def 'should update agent state'() {
        when:
        def state = new Agent<StateObj>(new StateObj())
        int i = 0
        state.addListener { a, b -> i++ }

        state.update { StateObj it ->  it.incSubmitted()  }
        state.update { StateObj it ->  it.incCompleted() }
        state.update  { StateObj it ->  it.poison()  }
        state.await()
        then:
        state.val.finished
        i == 3

        when:
        state = new Agent<StateObj>(new StateObj())
        state.update { StateObj it ->  it.incSubmitted()  }
        state.update  { StateObj it ->  it.poison()  }
        state.await()
        then:
        !state.val.finished

    }

    def 'should update agent state 2'() {

        when:
        def agent = new Agent<List>([])
        int i = 0
        agent.addListener { a, b -> println ">>: $a -- $b"; i++ }

        agent.send { it.add(1); (this as Agent).updateValue(it) }
        agent.send { it.add(2); (this as Agent).updateValue(it) }
        agent.await()
        then:
        agent.val == [1,2]

    }

    def 'should return `ignore` strategy' () {

        given:
        def task
        def proc = [:] as TaskProcessor
        def error = Mock(ProcessException)

        when:
        task = new TaskRun()
        task.config = new TaskConfig()
        then:
        proc.checkErrorStrategy(task, error, 1, 1, 0) == ErrorStrategy.TERMINATE

        when:
        task = new TaskRun()
        task.config = new TaskConfig(errorStrategy: 'ignore')
        then:
        proc.checkErrorStrategy(task, error, 10, 10, 0) == ErrorStrategy.IGNORE

        when:
        task = new TaskRun()
        task.config = new TaskConfig(errorStrategy: 'finish')
        then:
        proc.checkErrorStrategy(task, error, 1, 1, 0) == ErrorStrategy.FINISH

    }

    def 'should return TERMINATE or FINISH error strategy`' () {
        given:
        def task
        def proc = [:] as TaskProcessor
        def error = Mock(ProcessUnrecoverableException)

        when:
        task = new TaskRun()
        task.config = new TaskConfig(errorStrategy: 'retry')
        then:
        proc.checkErrorStrategy(task, error, 1, 1, 0) == ErrorStrategy.TERMINATE

        when:
        task = new TaskRun()
        task.config = new TaskConfig(errorStrategy: 'ignore')
        then:
        proc.checkErrorStrategy(task, error, 1, 1, 0) == ErrorStrategy.TERMINATE

        when:
        task = new TaskRun()
        task.config = new TaskConfig(errorStrategy: 'finish')
        then:
        proc.checkErrorStrategy(task, error, 1, 1, 0) == ErrorStrategy.FINISH

    }

    @Unroll
    def 'should return `retry` strategy' () {

        given:

        def task
        def error = Mock(ProcessException)
        def session = Mock(Session)
        session.getExecService() >> Mock(ExecutorService)

        def proc = [:] as TaskProcessor
        proc.session = session

        when:
        task = new TaskRun(context: new TaskContext(holder: [:]))
        task.config = new TaskConfig(errorStrategy: 'retry', maxErrors: MAX_ERRORS, maxRetries: MAX_RETRIES )
        then:
        proc.checkErrorStrategy(task, error, TASK_ERR_COUNT , PROC_ERR_COUNT, SUBMIT_RETRIES) == EXPECTED

        where:
        MAX_RETRIES | MAX_ERRORS    |   TASK_ERR_COUNT  |  PROC_ERR_COUNT   | SUBMIT_RETRIES    | EXPECTED
                1   |        3      |               0   |               0   | 0                 | ErrorStrategy.RETRY
                1   |        3      |               1   |               0   | 0                 | ErrorStrategy.RETRY
                1   |        3      |               2   |               0   | 0                 | ErrorStrategy.TERMINATE
                1   |        3      |               0   |               1   | 0                 | ErrorStrategy.RETRY
                1   |        3      |               0   |               2   | 0                 | ErrorStrategy.RETRY
                1   |        3      |               0   |               3   | 0                 | ErrorStrategy.TERMINATE
                3   |       -1      |               0   |               0   | 0                 | ErrorStrategy.RETRY
                3   |       -1      |               1   |               1   | 0                 | ErrorStrategy.RETRY
                3   |       -1      |               2   |               2   | 0                 | ErrorStrategy.RETRY
                3   |       -1      |               3   |               9   | 0                 | ErrorStrategy.RETRY
                3   |       -1      |               4   |               9   | 0                 | ErrorStrategy.TERMINATE
         and:
         // terminates when the submit retries is greater than the max retries
                1   |       -1      |               0   |               0   | 1                 | ErrorStrategy.RETRY
                1   |       -1      |               0   |               0   | 2                 | ErrorStrategy.TERMINATE
                3   |       -1      |               0   |               0   | 2                 | ErrorStrategy.RETRY
                3   |       -1      |               0   |               0   | 2                 | ErrorStrategy.RETRY
                3   |       -1      |               0   |               0   | 4                 | ErrorStrategy.TERMINATE

    }

    def 'should rerun a task failed with a retryable error regardless the error strategy' () {
        given:
        def executor = Mock(ExecutorService)
        def session = Mock(Session) { getExecService() >> executor }
        def proc = [:] as TaskProcessor
        proc.session = session
        and:
        def task = new TaskRun(name: 'foo', context: new TaskContext(holder: [:]))
        task.config = new TaskConfig(errorStrategy: 'terminate')
        def error = new ProcessFailedException('Process `foo` failed', new NodeTerminationException('Node terminated'))

        when:
        def result = proc.resumeOrDie(task, error)

        then:
        1 * executor.submit(_)
        result == ErrorStrategy.RETRY
        task.failCount == 1
        task.autoRetryCount == 1
        task.failed
        task.errorAction == ErrorStrategy.RETRY
    }

    def 'should preserve ordinary retries after #AUTOMATIC automatic retries' () {
        given:
        def pending = []
        def launched = []
        def executor = Mock(ExecutorService) {
            submit(_ as Runnable) >> { Runnable command ->
                pending << command
                return null
            }
        }
        def session = Mock(Session) { getExecService() >> executor }
        def cache = Mock(TaskCacheStrategy) {
            isEnabled(session) >> true
            resolve(*_) >> { TaskRun task, hash, tryCache, resolver -> launched << task }
        }
        def proc = new TaskProcessor(session: session, executor: Mock(Executor), name: 'foo', taskBody: new BodyDef({ 'echo test' }, '..'))
        proc.cacheStrategies = [cache]
        def task = new TaskRun(name: 'foo', processor: proc, context: new TaskContext(holder: [:]))
        task.config = new TaskConfig(errorStrategy: 'retry', maxRetries: 3, maxErrors: -1, attempt: 1)
        def disruption = new ProcessFailedException('Process failed', new NodeTerminationException('Node terminated'))

        when:
        (1..AUTOMATIC).each { attempt ->
            assert proc.resumeOrDie(task, disruption) == ErrorStrategy.RETRY
            pending.remove(0).run()
            task = launched.last()
            assert task.config.attempt == 1
            assert task.autoRetryCount == attempt
        }
        def result = proc.resumeOrDie(task, new ProcessFailedException('Application failed'))
        pending.remove(0).run()

        then:
        result == ErrorStrategy.RETRY
        launched.size() == AUTOMATIC + 1
        launched.last().config.attempt == 2
        task.config.retryCount == 1
        task.failCount == AUTOMATIC + 1

        where:
        AUTOMATIC << [1, 3]
    }

    def 'should apply the error strategy to a failed eval output' () {
        given:
        def executor = Mock(ExecutorService)
        def session = Mock(Session) { getExecService() >> executor }
        def proc = [:] as TaskProcessor
        proc.session = session
        and:
        def task = new TaskRun(name: 'foo', context: new TaskContext(holder: [:]))
        task.config = new TaskConfig(errorStrategy: STRATEGY, maxErrors: -1, maxRetries: 1)
        def error = new ProcessEvalException('Unable to evaluate output', 'cat flag.txt', 'cat: flag.txt: No such file or directory', 1)

        when:
        def result = proc.resumeOrDie(task, error)

        then:
        SUBMITS * executor.submit(_)
        result == EXPECTED
        task.failed
        task.errorAction == EXPECTED

        where:
        STRATEGY    | SUBMITS | EXPECTED
        'retry'     | 1       | ErrorStrategy.RETRY
        'ignore'    | 0       | ErrorStrategy.IGNORE
    }

    def 'should export env vars' () {

        given:
        def env

        when:
        env = TaskProcessor.bashEnvironmentScript([FOO:'hola',BAR:'ciao mondo'])
        then:
        env ==  '''
                export FOO="hola"
                export BAR="ciao mondo"
                '''
                .stripIndent().leftTrim()

        when:
        env = TaskProcessor.bashEnvironmentScript([FOO:null, BAR:''])
        then:
        env == "export FOO=''\nexport BAR=''\n"

    }

    def 'should bind fair outputs' () {
        given:
        def processor = Spy(TaskProcessor)
        processor.@config = Mock(ProcessConfig)
        processor.@isFair0 = true
        and:
        def task3 = Mock(TaskRun) { getIndex()>>3 }
        and:
        def task2 = Mock(TaskRun) { getIndex()>>2 }
        and:
        def task1 = Mock(TaskRun) { getIndex()>>1 }
        and:
        def task5 = Mock(TaskRun) { getIndex()>>5 }
        and:
        def task4 = Mock(TaskRun) { getIndex()>>4 }

        when:
        processor.fairBindOutputs0(task3)
        then:
        processor.@fairBuffers[2] == task3
        0 * processor.bindOutputs0(_)

        when:
        processor.fairBindOutputs0(task2)
        then:
        processor.@fairBuffers[1] == task2
        0 * processor.bindOutputs0(_)

        when:
        processor.fairBindOutputs0(task5)
        then:
        processor.@fairBuffers[4] == task5
        0 * processor.bindOutputs0(_)

        when:
        processor.fairBindOutputs0(task1)
        then:
        1 * processor.bindOutputs0(task1)
        then:
        1 * processor.bindOutputs0(task2)
        then:
        1 * processor.bindOutputs0(task3)
        and:
        processor.@fairBuffers.size() == 2
        processor.@fairBuffers[0] == null
        processor.@fairBuffers[1] == task5

        when:
        processor.fairBindOutputs0(task4)
        then:
        1 * processor.bindOutputs0(task4)
        then:
        1 * processor.bindOutputs0(task5)
        then:
        processor.@fairBuffers.size()==0
    }

    def 'should create a task preview' () {
        given:
        def config = new ProcessConfig([cpus: 10, memory: '100 GB', resourceLabels: [team: 'genomics']])
        def EXEC = Mock(Executor) { getName()>>'exec-name'}
        def BODY = Mock(BodyDef) { getType()>>ScriptType.SCRIPTLET }
        def SESS = Mock(Session) { getAutoResourceLabels() >> ['nextflow.io/runName': 'crazy_darwin'] }
        def processor = new TaskProcessor(config: config, name: 'proc-name', executor: EXEC, taskBody: BODY, session: SESS)

        when:
        def result = processor.createTaskPreview()
        then:
        result.config.process == 'proc-name'
        result.config.executor == 'exec-name'
        result.config.getCpus() == 10
        result.config.getMemory() == MemoryUnit.of('100 GB')
        and:
        // the auto resource labels are merged under the declared ones
        result.config.getResourceLabels() == ['nextflow.io/runName': 'crazy_darwin', team: 'genomics']
    }

    def 'should create a task run with the auto resource labels' () {
        given:
        def config = new ProcessConfig([resourceLabels: [team: 'genomics', 'nextflow.io/runName': 'custom']])
        def EXEC = Mock(Executor) { getName()>>'exec-name'}
        def BODY = Mock(BodyDef) { getType()>>ScriptType.SCRIPTLET }
        def SESS = Mock(Session) { getAutoResourceLabels() >> ['nextflow.io/runName': 'crazy_darwin', 'nextflow.io/sessionId': '1a2b3c'] }
        def processor = new TaskProcessor(config: config, name: 'proc-name', executor: EXEC, taskBody: BODY, session: SESS)

        when:
        def task = processor.createTaskRun(new TaskStartParams(TaskId.of(1), 1))
        then:
        // the auto labels reach the task config, and the declared label still wins
        task.config.getResourceLabels() == [
                'nextflow.io/sessionId': '1a2b3c',
                'nextflow.io/runName': 'custom',
                team: 'genomics' ]
    }

    def 'should create a task run with no auto resource labels when the feature is off' () {
        given:
        def config = new ProcessConfig([resourceLabels: [team: 'genomics']])
        def EXEC = Mock(Executor) { getName()>>'exec-name'}
        def BODY = Mock(BodyDef) { getType()>>ScriptType.SCRIPTLET }
        def SESS = Mock(Session) { getAutoResourceLabels() >> [:] }
        def processor = new TaskProcessor(config: config, name: 'proc-name', executor: EXEC, taskBody: BODY, session: SESS)

        when:
        def task = processor.createTaskRun(new TaskStartParams(TaskId.of(1), 1))
        then:
        task.config.getResourceLabels() == [team: 'genomics']
    }

    @Unroll
    def 'should apply input file arity' () {
        given:
        def executor = Mock(Executor)
        executor.isForeignFile(_) >> false
        def session = Mock(Session)
        def config = new ProcessConfigV1(Mock(BaseScript), null)
        def processor = Spy(new TaskProcessor(session:session, executor:executor, config:config))
        def foreignFiles = Mock(FilePorter.Batch)
        and:
        def context = new TaskContext(holder: new HashMap<String, Object>())
        def task = new TaskRun(
                name: 'foo',
                type: ScriptType.SCRIPTLET,
                context: context,
                config: new TaskConfig())

        when:
        def param = new FileInParam(config)
                .setPathQualifier(true)
                .bind(FILE_NAME)
        if( ARITY )
            param.setArity(ARITY)
        and:
        task.setInput(param)

        processor.resolveTaskInputs(task, [FILE_VALUE], foreignFiles )
        then:
        context.get(FILE_NAME) == EXPECTED

        where:
        FILE_NAME       | FILE_VALUE                                | ARITY     | EXPECTED
        'file.txt'      | '/some/file.txt'                          | null      | Path.of('/some/file.txt')
        'file.*'        | '/some/file.txt'                          | null      | Path.of('/some/file.txt')
        'file.*'        | ['/some/file1.txt','/some/file2.txt']     | null      | [Path.of('/some/file1.txt'), Path.of('/some/file2.txt')]
        '*'             | ['/some/file1.txt','/some/file2.txt']     | null      | [Path.of('/some/file1.txt'), Path.of('/some/file2.txt')]
        '*'             | []                                        | null      | []

        and:
        'file.txt'      | '/some/file.txt'                          | '1'      | Path.of('/some/file.txt')
        'f*'            | '/some/file.txt'                          | '1'      | Path.of('/some/file.txt')
        'f*'            | '/some/file.txt'                          | '1..2'   | [Path.of('/some/file.txt')]
        'f*'            | '/some/file.txt'                          | '1..*'   | [Path.of('/some/file.txt')]
        'f*'            | '/some/file.txt'                          | '1..*'   | [Path.of('/some/file.txt')]
        'f*'            | ['/some/file.txt']                        | '1..*'   | [Path.of('/some/file.txt')]
        'f*'            | ['/some/file1.txt', '/some/file2.txt']    | '1..*'   | [Path.of('/some/file1.txt'), Path.of('/some/file2.txt')]
    }

    def 'should report input file arity error' () {
        given:
        def executor = Mock(Executor)
        executor.isForeignFile(_) >> false
        def session = Mock(Session)
        def config = new ProcessConfigV1(Mock(BaseScript), null)
        def processor = Spy(new TaskProcessor(session:session, executor:executor, config:config))
        def foreignFiles = Mock(FilePorter.Batch)
        and:
        def context = new TaskContext(holder: new HashMap<String, Object>())
        def task = new TaskRun(
                name: 'foo',
                type: ScriptType.SCRIPTLET,
                context: context,
                config: new TaskConfig())

        when:
        def param = new FileInParam(config)
                .setPathQualifier(true)
                .bind(FILE_NAME)
        if( ARITY )
            param.setArity(ARITY)
        and:
        task.setInput(param)

        processor.resolveTaskInputs(task, [FILE_VALUE], foreignFiles)
        then:
        def e = thrown(IllegalArityException)
        e.message == ERROR

        where:
        FILE_NAME       | FILE_VALUE                                | ARITY     | ERROR
        'file.txt'      | []                                        | '0'       | 'Path arity max value must be greater or equals to 1'
        'file.txt'      | []                                        | '1'       | 'Incorrect number of input files for process `foo` -- expected 1, found 0'
        'f*'            | []                                        | '1..*'    | 'Incorrect number of input files for process `foo` -- expected 1..*, found 0'
        'f*'            | '/some/file.txt'                          | '2..*'    | 'Incorrect number of input files for process `foo` -- expected 2..*, found 1'
        'f*'            | ['/some/file.txt']                        | '2..*'    | 'Incorrect number of input files for process `foo` -- expected 2..*, found 1'
        'f*'            | ['/a','/b']                               | '3'       | 'Incorrect number of input files for process `foo` -- expected 3, found 2'
    }

    @Unroll
    def 'should allow the same input file to be staged by multiple inputs in typed process' () {
        given:
        def executor = Mock(Executor)
        executor.isForeignFile(_) >> false
        def config = new ProcessConfigV2(Mock(BaseScript), 'foo')
        config.getInputs().addParam('x', Path, false)
        config.getInputs().addParam('y', Object, false)
        config.getInputs().addFile(new ProcessFileInput(null, { -> x }))
        config.getInputs().addFile(new ProcessFileInput(null, { -> y }))
        def processor = new TaskProcessor(name: 'foo', session: Mock(Session), executor: executor, config: config)
        and:
        def task = new TaskRun(
                name: 'foo',
                type: ScriptType.SCRIPTLET,
                context: new TaskContext(holder: new HashMap<String, Object>()),
                config: new TaskConfig())

        when:
        processor.resolveTaskInputs(task, [Path.of('/a/reads.fq'), Y, true], Mock(FilePorter.Batch))
        then:
        task.inputFilesMap == EXPECTED

        where:
        Y                                                   | EXPECTED
        Path.of('/b/other.fq')                              | ['reads.fq': Path.of('/a/reads.fq'), 'other.fq': Path.of('/b/other.fq')]
        [Path.of('/a/reads.fq')]                            | ['reads.fq': Path.of('/a/reads.fq')]
        [Path.of('/a/reads.fq'), Path.of('/b/other.fq')]    | ['reads.fq': Path.of('/a/reads.fq'), 'other.fq': Path.of('/b/other.fq')]
    }

    @Unroll
    def 'should report input file name collision for typed process' () {
        given:
        def executor = Mock(Executor)
        executor.isForeignFile(_) >> false
        def config = new ProcessConfigV2(Mock(BaseScript), 'foo')
        config.getInputs().addParam('x', Path, false)
        config.getInputs().addParam('y', Object, false)
        config.getInputs().addFile(new ProcessFileInput(null, { -> x }))
        config.getInputs().addFile(new ProcessFileInput(PATTERN, { -> y }))
        def processor = new TaskProcessor(name: 'foo', session: Mock(Session), executor: executor, config: config)
        and:
        def task = new TaskRun(
                name: 'foo',
                type: ScriptType.SCRIPTLET,
                context: new TaskContext(holder: new HashMap<String, Object>()),
                config: new TaskConfig())

        when:
        processor.resolveTaskInputs(task, [Path.of('/a/reads.fq'), Y, true], Mock(FilePorter.Batch))
        then:
        def e = thrown(ProcessUnrecoverableException)
        e.message == 'Process `foo` input file name collision -- There are multiple input files for each of the following file names: reads.fq (/a/reads.fq, /b/reads.fq)'

        where:
        Y                                                   | PATTERN
        Path.of('/b/reads.fq')                              | null
        [Path.of('/b/reads.fq')] as Set                     | null
        [Path.of('/a/reads.fq'), Path.of('/b/reads.fq')]    | null
        Path.of('/b/reads.fq')                              | '*'
        [Path.of('/b/reads.fq')]                            | '*'
    }

    def 'should truncate input file name collision message' () {
        given:
        def executor = Mock(Executor)
        executor.isForeignFile(_) >> false
        def config = new ProcessConfigV2(Mock(BaseScript), 'foo')
        config.getInputs().addParam('xs', Object, false)
        config.getInputs().addFile(new ProcessFileInput(null, { -> xs }))
        def processor = new TaskProcessor(name: 'foo', session: Mock(Session), executor: executor, config: config)
        and:
        def task = new TaskRun(
                name: 'foo',
                type: ScriptType.SCRIPTLET,
                context: new TaskContext(holder: new HashMap<String, Object>()),
                config: new TaskConfig())
        and:
        def files = (1..12).collectMany { i -> (1..5).collect { j -> Path.of("/work/${j}/file${i}.txt") } }

        when:
        processor.resolveTaskInputs(task, [files, true], Mock(FilePorter.Batch))
        then:
        def e = thrown(ProcessUnrecoverableException)
        def names = (1..10).collect { i -> "file${i}.txt (/work/1/file${i}.txt, /work/2/file${i}.txt, /work/3/file${i}.txt, ... 2 more)" }
        e.message == "Process `foo` input file name collision -- There are multiple input files for each of the following file names: ${names.join(', ')}, ... 2 more"
    }

    def 'should report input file name collision for typed process with explicit stage name' () {
        given:
        def executor = Mock(Executor)
        executor.isForeignFile(_) >> false
        def config = new ProcessConfigV2(Mock(BaseScript), 'foo')
        config.getInputs().addParam('x', Path, false)
        config.getInputs().addParam('y', Path, false)
        config.getInputs().addFile(new ProcessFileInput(null, { -> x }))
        config.getInputs().addFile(new ProcessFileInput('reads.fq', { -> y }))
        def processor = new TaskProcessor(name: 'foo', session: Mock(Session), executor: executor, config: config)
        and:
        def task = new TaskRun(
                name: 'foo',
                type: ScriptType.SCRIPTLET,
                context: new TaskContext(holder: new HashMap<String, Object>()),
                config: new TaskConfig())

        when:
        processor.resolveTaskInputs(task, [Path.of('/a/reads.fq'), Path.of('/b/other.fq'), true], Mock(FilePorter.Batch))
        then:
        def e = thrown(ProcessUnrecoverableException)
        e.message == 'Process `foo` input file name collision -- There are multiple input files for each of the following file names: reads.fq (/a/reads.fq, /b/other.fq)'
    }

    def 'should report input file name collision for typed process with tuple input' () {
        given:
        def executor = Mock(Executor)
        executor.isForeignFile(_) >> false
        def config = new ProcessConfigV2(Mock(BaseScript), 'foo')
        config.getInputs().addTupleParam([new ProcessInput('x', Path, false), new ProcessInput('y', Path, false)], Tuple)
        config.getInputs().addFile(new ProcessFileInput(null, { -> x }))
        config.getInputs().addFile(new ProcessFileInput(null, { -> y }))
        def processor = new TaskProcessor(name: 'foo', session: Mock(Session), executor: executor, config: config)
        and:
        def task = new TaskRun(
                name: 'foo',
                type: ScriptType.SCRIPTLET,
                context: new TaskContext(holder: new HashMap<String, Object>()),
                config: new TaskConfig())

        when:
        processor.resolveTaskInputs(task, [[Path.of('/a/reads.fq'), Path.of('/b/reads.fq')], true], Mock(FilePorter.Batch))
        then:
        def e = thrown(ProcessUnrecoverableException)
        e.message == 'Process `foo` input file name collision -- There are multiple input files for each of the following file names: reads.fq (/a/reads.fq, /b/reads.fq)'
    }

    def 'should submit a task' () {
        given:
        def exec = Mock(Executor)
        def proc = Spy(new TaskProcessor(executor: exec))
        and:
        def task = Mock(TaskRun)
        def hash = HashCode.fromString('0123456789abcdef')
        def workDir = Path.of('/work')

        when:
        proc.submitTask(task, hash, workDir)
        then:
        task.getConfig() >> new TaskConfig()
        and:
        1 * exec.submit(task)
    }

    def 'should collect a task' () {
        given:
        def exec = Mock(Executor)
        def collector = Mock(TaskArrayCollector)
        def proc = Spy(new TaskProcessor(executor: exec, arrayCollector: collector))
        and:
        def task = Mock(TaskRun)
        def hash = HashCode.fromString('0123456789abcdef')
        def workDir = Path.of('/work')

        when:
        proc.submitTask(task, hash, workDir)
        then:
        task.getConfig() >> new TaskConfig()
        and:
        1 * collector.collect(task)
        0 * exec.submit(task)

        when:
        proc.submitTask(task, hash, workDir)
        then:
        task.getConfig() >> new TaskConfig(attempt: 2)
        and:
        0 * collector.collect(task)
        1 * exec.submit(task)
    }

    def 'dispatches the task resolution to the first enabled TaskCacheStrategy'() {
        given:
        def session = Mock(Session)
        def processor = new TaskProcessor(session: session, executor: Mock(Executor))
        def task = Mock(TaskRun)
        def hash = HashCode.fromInt(1)
        def disabled = Mock(TaskCacheStrategy)
        def enabled = Mock(TaskCacheStrategy)

        when: 'strategies are asked in priority order; the first one enabled for the session wins'
        processor.cacheStrategies = [disabled, enabled]
        processor.checkCachedOrLaunchTask(task, hash, true)
        then:
        1 * disabled.isEnabled(session) >> false
        1 * enabled.isEnabled(session) >> true
        1 * enabled.resolve(task, hash, true, { it instanceof TaskResolver })
        0 * disabled.resolve(*_)

        when: 'the choice is made once per processor'
        processor.checkCachedOrLaunchTask(task, hash, false)
        then:
        0 * _.isEnabled(_)
        1 * enabled.resolve(task, hash, false, processor.getTaskResolver())
    }

    def 'uses the default strategy when no registered strategy is enabled, and resolves them lazily'() {
        given: 'a processor that has not resolved anything yet, in a JVM with no plugin system initialised'
        def processor = new TaskProcessor(session: Mock(Session), executor: Mock(Executor))

        expect:
        processor.cacheStrategies == null

        when:
        def strategy = processor.getCacheStrategy()
        then: 'the registry was consulted once and yielded the default'
        processor.cacheStrategies != null
        strategy instanceof DefaultTaskCacheStrategy
        processor.getCacheStrategy().is(strategy)

        when: 'every registered strategy abstains'
        def other = new TaskProcessor(session: Mock(Session), executor: Mock(Executor))
        other.cacheStrategies = [ Mock(TaskCacheStrategy) { isEnabled(_) >> false } ]
        then:
        other.getCacheStrategy() instanceof DefaultTaskCacheStrategy
    }

    def 'the task resolver adapts the primitives of the processor'() {
        given:
        def cache = Mock(CacheDB)
        def session = Mock(Session) { getCache() >> cache }
        def exec = Mock(Executor) { getWorkDir() >> Paths.get('/work') }
        def processor = new TaskProcessor(session: session, executor: exec)
        def resolver = processor.getTaskResolver()
        def hash = HashCode.fromString('0123456789abcdef')
        def entry = new TaskEntry(Mock(TraceRecord), null)
        def task = Mock(TaskRun) { getConfig() >> new TaskConfig() }

        when: 'an entry lookup'
        def found = resolver.entry(hash)
        then: 'goes to the session cache, on behalf of this processor'
        1 * cache.getTaskEntry(hash, processor) >> entry
        found.is(entry)

        expect: 'the work dir of a hash is the one the executor work root maps it to'
        resolver.workDirFor(hash) == Paths.get('/work/01/23456789abcdef')

        when: 'a launch'
        resolver.launch(task, hash, Paths.get('/work/01/23456789abcdef'))
        then: 'submits the task'
        1 * exec.submit(task)

        when: 'a resume of a work dir with no exit file'
        def folder = Files.createTempDirectory('wd')
        def copy = new TaskRun(type: ScriptType.SCRIPTLET, config: new TaskConfig(), name: 'foo')
        def cloned = 0
        def original = Mock(TaskRun) { clone() >> { cloned++; copy } }
        def resumed = resolver.resume(original, hash, folder, entry)
        then: 'is the cached-output check on a COPY of the task (the original stays launchable), which reports it as not resumable'
        cloned == 1
        !resumed

        cleanup:
        folder?.deleteDir()
    }

    def 'should collect the paths nested in task inputs' () {
        given:
        def a = Path.of('/data/a.txt')
        def r1 = Path.of('/data/r1.fq')
        def r2 = Path.of('/data/r2.fq')
        def bam = Path.of('/data/s1.bam')
        def inputs = [a, 'sample1', [r1, r2] as Set, new ArrayBag([r2]), new RecordMap(id: 's1', bam: bam), [[r1]], null]

        expect:
        TaskProcessor.collectPaths(inputs, new HashSet<Path>()) == [a, r1, r2, bam] as Set
        TaskProcessor.collectPaths('sample1', new HashSet<Path>()).isEmpty()
    }

    def 'should resolve the stage directives of a typed process' () {
        given:
        def x = Path.of('/data/x.fa')
        def y = Path.of('/data/y.fq')
        def helper = Path.of('/data/helper.sh')
        def executor = Mock(Executor)
        executor.isForeignFile(_) >> false
        def config = new ProcessConfigV2(Mock(BaseScript), 'foo')
        config.getInputs().addParam('id', String, false)
        config.getInputs().addParam('x', Path, false)
        config.getInputs().addParam('y', Path, false)
        config.getInputs().addEnv('GREETING', { -> "hello ${id}" })
        config.getInputs().setStdin({ -> "${id}: one" })
        and: 'user-defined stagers'
        config.getInputs().addFile(new ProcessFileInput('q.fa', { -> x }))
        config.getInputs().addFile(new ProcessFileInput('h.sh', { -> helper }))
        and: 'default stagers'
        config.getInputs().addFile(new ProcessFileInput(null, { -> x }))
        config.getInputs().addFile(new ProcessFileInput(null, { -> y }))
        def processor = new TaskProcessor(name: 'foo', session: Mock(Session), executor: executor, config: config)
        and:
        def task = new TaskRun(
                name: 'foo',
                type: ScriptType.SCRIPTLET,
                context: new TaskContext(holder: new HashMap<String, Object>()),
                config: new TaskConfig())

        when:
        processor.resolveTaskInputs(task, ['s1', x, y, true], Mock(FilePorter.Batch))
        then:
        task.inputFilesMap == ['q.fa': x, 'y.fq': y, 'h.sh': helper]
        task.inputEnv == [GREETING: 'hello s1']
        task.stdin.toString() == 's1: one'
        and: 'only the staged files that are not task inputs are hashed'
        task.stageAsFiles*.sourcePath == [helper]
    }
}
