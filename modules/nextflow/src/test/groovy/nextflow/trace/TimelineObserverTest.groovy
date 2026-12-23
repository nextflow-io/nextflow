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

package nextflow.trace

import java.time.OffsetDateTime

import groovy.json.JsonSlurper
import nextflow.NextflowMeta
import nextflow.processor.TaskHandler
import nextflow.processor.TaskId
import nextflow.script.WorkflowMetadata
import nextflow.util.Duration
import nextflow.trace.event.TaskEvent
import spock.lang.Specification
import spock.lang.Unroll
import test.TestHelper

/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class TimelineObserverTest extends Specification {
    def 'should return timeline in json format' () {

        given:
        def now = 1429821425141
        def r1 = new TraceRecord()
        r1.task_id = '1'
        r1.name = 'foo'
        r1.process = 'alpha'
        r1.peak_rss = 50_000_000

        def r2 = new TraceRecord()
        r2.task_id = '2'
        r2.name = 'bar'
        r2.submit = now
        r2.start = now + 100
        r2.complete = now + 500
        r2.realtime = 400
        r2.duration = 500
        r2.process = 'alpha'
        r2.peak_rss = 60_000_000
        r2.cached = true

        def r3 = new TraceRecord()
        r3.task_id = '3'
        r3.name = 'baz'
        r3.submit = now
        r3.start = now + 200
        r3.complete = now + 700
        r3.realtime = 500
        r3.duration = 700
        r3.process = 'beta'
        r3.peak_rss = 70_000_000

        and:
        def observer = Spy(TimelineObserver)
        observer.@beginMillis = 1000
        observer.@startMillis = 1000
        observer.@endMillis = 3500
        observer.@records['1'] = r1
        observer.@records['2'] = r2
        observer.@records['3'] = r3

        expect:
        observer.renderData().toString() == /
            {
                "elapsed": "2.5s",
                "beginningMillis": 1000,
                "endingMillis": 3500,
                "processes": [
                    {"label": "foo", "process": "alpha", "cached": false, "index": 0, "times": []},
                    {"label": "bar", "process": "alpha", "cached": true, "index": 0, "times": [{"starting_time": 1429821425141, "ending_time": 1429821425241}, {"starting_time": 1429821425241, "ending_time": 1429821425641, "label": "500ms \\/ 57.2 MB \\/ CACHED"}]},
                    {"label": "baz", "process": "beta", "cached": false, "index": 1, "times": [{"starting_time": 1429821425141, "ending_time": 1429821425341}, {"starting_time": 1429821425341, "ending_time": 1429821425841, "label": "700ms \\/ 66.8 MB"}]}
                ]
            }
            /
            .stripIndent().leftTrim()
    }

    def 'should add records' () {

        given:
        def now = 1429821425141
        def r1 = new TraceRecord()
        r1.task_id = TaskId.of(1)
        r1.name = 'foo'
        r1.process = 'alpha'

        def r2 = new TraceRecord()
        r2.task_id = TaskId.of(2)
        r2.name = 'bar'
        r2.submit = now
        r2.start = now + 100
        r2.complete = now + 500
        r2.realtime = 400
        r2.duration = 500
        r2.process = 'alpha'

        def r3 = new TraceRecord()
        r3.task_id = TaskId.of(3)
        r3.name = 'baz'
        r3.submit = now
        r3.start = now + 200
        r3.complete = now + 700
        r3.realtime = 500
        r3.duration = 700
        r3.process = 'beta'

        def h1 = Mock(TaskHandler)
        h1.getTask() >> [id: TaskId.of(1)]
        h1.getTraceRecord() >> r1

        def h2 = Mock(TaskHandler)
        h2.getTask() >> [id: TaskId.of(2)]
        h2.getTraceRecord() >> r2

        def h3 = Mock(TaskHandler)
        h3.getTask() >> [id: TaskId.of(3)]
        h3.getTraceRecord() >> r3

        when:
        def observer = new TimelineObserver()
        observer.onTaskComplete(new TaskEvent(h1, h1.getTraceRecord()))
        observer.onTaskComplete(new TaskEvent(h2, h2.getTraceRecord()))
        observer.onTaskComplete(new TaskEvent(h3, h3.getTraceRecord()))
        then:
        observer.records[TaskId.of(1)] == r1
        observer.records[TaskId.of(2)] == r2
        observer.records[TaskId.of(3)] == r3

    }

    def 'should create html file' () {

        given:
        def now = 1429821425141
        def r1 = new TraceRecord()
        r1.task_id = '1'
        r1.name = 'foo'
        r1.process = 'alpha'

        def r2 = new TraceRecord()
        r2.task_id = '2'
        r2.name = 'bar'
        r2.submit = now
        r2.start = now + 100
        r2.complete = now + 500
        r2.realtime = 400
        r2.duration = 500
        r2.process = 'alpha'
        r2.peak_rss = 60_000_000

        def r3 = new TraceRecord()
        r3.task_id = '3'
        r3.name = 'baz'
        r3.submit = now
        r3.start = now + 200
        r3.complete = now + 700
        r3.realtime = 500
        r3.duration = 700
        r3.process = 'beta'
        r3.peak_rss = 70_000_000

        def file = TestHelper.createInMemTempFile('report.html')
        def observer = new TimelineObserver(reportFile: file)
        observer.beginMillis = 1000
        observer.startMillis = 1000
        observer.endMillis = 3500
        observer.records['1'] = r1
        observer.records['2'] = r2
        observer.records['3'] = r3

        when:
        observer.renderHtml()
        def html = file.text
        then:
        // no workflow metadata available: fallback header, no command block, no version
        html.contains('<title>Nextflow Execution Timeline</title>')
        html.contains('<span id="label_launch"></span>')
        !html.contains('Nextflow command')
        html.contains('Generated by <a href="https://www.nextflow.io" target="_blank">Nextflow</a>\n')
        and:
        // the tasks payload is embedded
        html.contains('"label": "bar", "process": "alpha"')
        html.contains('"label": "baz", "process": "beta"')
        html.contains('"elapsed": "2.5s"')

    }

    def 'should render the run details in the html header' () {

        given:
        def file = TestHelper.createInMemTempFile('timeline.html')
        def observer = Spy(new TimelineObserver(reportFile: file))
        observer.@beginMillis = 1000
        observer.@startMillis = 1000
        observer.@endMillis = 3500
        and:
        def workflow = newWorkflow(runName: 'happy_turing', commandLine: 'nextflow run hello -with-timeline')

        when:
        observer.renderHtml()
        def html = file.text
        then:
        1 * observer.getWorkflowMetadata() >> workflow
        and:
        html.contains('<title>[happy_turing] Nextflow Execution Timeline</title>')
        html.contains('<span class="navbar-text">\n      [happy_turing]\n    </span>')
        html.contains('<h2 class="text-muted mb-4"><samp>[happy_turing]</samp> </h2>')
        html.contains('(duration: <strong>2m 30s</strong>)')
        html.contains('<code>nextflow run hello -with-timeline</code>')
        html.contains('Nextflow</a>, version 25.04.0')
        !html.contains('<span id="label_launch">')
    }

    @Unroll
    def 'should render the workflow status: #EXPECTED' () {

        given:
        def file = TestHelper.createInMemTempFile('timeline.html')
        def observer = Spy(new TimelineObserver(reportFile: file))
        def workflow = newWorkflow(success: SUCCESS, resume: RESUME, exitStatus: 137)
        workflow.stats.@ignoredCount = IGNORED

        when:
        observer.renderHtml()
        def html = file.text
        then:
        1 * observer.getWorkflowMetadata() >> workflow
        and:
        html.contains(EXPECTED)
        html.contains('<em>(resumed run)</em>') == RESUME

        where:
        SUCCESS | IGNORED | RESUME | EXPECTED
        true    | 0       | false  | '<div class="alert alert-success mb-4">'
        true    | 2       | true   | '<div class="alert alert-warning mb-4">'
        false   | 0       | false  | 'to fail was: <code>137</code>'
    }

    def 'should render a self-contained html file' () {

        given:
        def file = TestHelper.createInMemTempFile('timeline.html')
        def observer = Spy(new TimelineObserver(reportFile: file))

        when:
        observer.renderHtml()
        def html = file.text
        then:
        1 * observer.getWorkflowMetadata() >> newWorkflow()
        and:
        // css and js assets are inlined, nothing is fetched from the network
        !html.contains('<script src=')
        !(html =~ /<link[^>]+rel=.stylesheet/)
        !html.contains('fonts.googleapis.com')
        html.contains('Bootstrap v4')
        html.contains('d3.timeline')
        !(html =~ /<(?:script|img|iframe)[^>]+src=["']https?:/)
        // the favicon is the only external link tag, as in the execution report
        (html =~ /<link[^>]+href=["']https?:/).count == 1
    }

    def 'should escape the command line in the html header' () {

        given:
        def file = TestHelper.createInMemTempFile('timeline.html')
        def observer = Spy(new TimelineObserver(reportFile: file))
        def workflow = newWorkflow(commandLine: "nextflow run main.nf --filter 'a<b && c>d' --title '<script>alert(1)</script>'")

        when:
        observer.renderHtml()
        def html = file.text
        then:
        1 * observer.getWorkflowMetadata() >> workflow
        and:
        html.contains("<code>nextflow run main.nf --filter 'a&lt;b &amp;&amp; c&gt;d' --title '&lt;script&gt;alert(1)&lt;/script&gt;'</code>")
        !html.contains('<script>alert(1)</script>')
    }

    def 'should escape task and process names in the json payload' () {

        given:
        def r1 = new TraceRecord()
        r1.task_id = '1'
        r1.name = 'foo "bar" </script> \\ baz'
        r1.process = 'al"pha\\'
        r1.submit = 1000
        r1.start = 1100
        r1.complete = 1500
        r1.realtime = 400

        def r2 = new TraceRecord()
        r2.task_id = '2'
        r2.name = 'pending'
        r2.process = 'beta'

        def observer = new TimelineObserver()
        observer.@beginMillis = 1000
        observer.@startMillis = 1000
        observer.@endMillis = 2000
        observer.@records['1'] = r1
        observer.@records['2'] = r2

        when:
        def payload = observer.renderData()
        def json = new JsonSlurper().parseText(payload)
        then:
        // a task name cannot terminate the inline script that embeds the payload
        !payload.contains('</script>')
        payload.contains('<\\/script>')
        and:
        // the payload is valid JSON and round-trips the original values
        json.processes[0].label == 'foo "bar" </script> \\ baz'
        json.processes[0].process == 'al"pha\\'
        json.processes[0].times.size() == 2
        and:
        // a task not yet started has no time segments
        json.processes[1].label == 'pending'
        json.processes[1].process == 'beta'
        json.processes[1].times == []
    }

    def 'should render the data when a task is submitted in the meantime' () {
        given:
        def observer = new TimelineObserver()
        observer.@endMillis = 1000
        and:
        def late = new TraceRecord([task_id: TaskId.of(3), process: 'late', name: 'late'])
        def submission = new Thread({ observer.onTaskSubmit(new TaskEvent(null, late)) })
        and:
        def first = new TraceRecord([task_id: TaskId.of(1), process: 'fastqc', name: 'fastqc-1']) {
            @Override
            Object get(String name) {
                if( name == 'name' ) {
                    submission.start()
                    while( submission.state !in [Thread.State.BLOCKED, Thread.State.TERMINATED] )
                        sleep(1)
                }
                return super.get(name)
            }
        }
        def second = new TraceRecord([task_id: TaskId.of(2), process: 'fastqc', name: 'fastqc-2'])
        and:
        observer.onTaskSubmit(new TaskEvent(null, first))
        observer.onTaskSubmit(new TaskEvent(null, second))

        when:
        def json = new JsonSlurper().parseText(observer.renderData()) as Map
        submission.join()
        then:
        json.processes.label == ['fastqc-1', 'fastqc-2']
        and:
        observer.@records.size() == 3
    }

    private static WorkflowMetadata newWorkflow(Map opts=[:]) {
        def start = OffsetDateTime.parse('2025-05-01T10:00:00Z')
        def params = [
            runName: 'test_run',
            start: start,
            complete: start.plusSeconds(150),
            duration: Duration.of('150s'),
            commandLine: 'nextflow run main.nf',
            success: true,
            resume: false,
            stats: new WorkflowStats(),
            nextflow: new NextflowMeta('25.04.0', 1000, '2025-05-01')
        ]
        params.putAll(opts)
        return new WorkflowMetadata(params)
    }

}
