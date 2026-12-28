# Iterate operator

- Authors: Ben Sherman
- Status: draft
- Date: 2026-12-28
- Tags: lang, dataflow, processes, operators, static-types

## Summary

Add an `iterate` operator that repeats a step on each value of a channel until a condition is met, and emits the final result. The step and the condition are closures that can call typed processes, as described in [Process calls in operator closures](20261228-process-calls-in-closures.md).

## Problem Statement

Some analyses repeat a step until a condition is met: refine a model until it scores well enough, polish an assembly until it stops changing, or search for a parameter value. The number of steps depends on the results, so it cannot be known when the workflow graph is built.

Nextflow has two ways to do this today:

- **Process and workflow recursion**, a preview feature. `recurse` feeds the outputs of a process or workflow back into its inputs. The inputs and outputs must match, and reduction operators such as `collect` hang in a recursive workflow.
- **A feedback channel**, in which a process reads from and writes to the same topic, and `until` closes the topic. The loop is implicit, and the author has to make sure that it terminates.

In both cases the loop is a cycle in the dataflow graph. A cycle describes a single loop well, but not many independent ones. If each of 500 samples has to converge on its own, the values of different samples and iterations are interleaved in the same channels, and have to be matched up again by key.

## Goals

- Repeat a sequence of process calls until a condition on the result is met.
- Iterate on many values independently and concurrently, each with its own number of iterations.
- Keep building the whole graph before execution, with no cycles.
- Make the loop state explicit and statically typed.

## Non-goals

- `for` and `while` statements.
- Loops over a whole channel, where an iteration scatters and gathers with operators.
- Parallel process calls within an iteration.
- Legacy workflows and processes.

## Considered Options

1. Extend `recurse`.
2. A `loop { } until( )` construct based on feedback channels.
3. `while` statements in `map` closures.
4. An `iterate` operator.

## Pros and Cons of the Options

### 1. Extend `recurse`

- Good, because it exists.
- Good, because a recursive workflow can use operators.
- Bad, because the outputs of a process must match its inputs, so workflow logic ends up in the process definition.
- Bad, because it runs a single loop, not one per value.

### 2. `loop { } until( )`

```nextflow
loop(state: init) {
    x = PROC1(state)
    state = PROC2(x)
} until( CONDITION(state) )
```

- Good, because the loop body is ordinary workflow code, including operators.
- Bad, because it needs new syntax, feedback channels, and an operator that stops each loop.
- Bad, because independent loops require every value to be tagged and matched by sample and iteration.
- Bad, because reduction operators in the body wait for a channel that does not close until the loop ends.

### 3. `while` in `map` closures

```nextflow
ch_samples.map { s ->
    def state = SETUP(s)
    while( state.score < 100 )
        state = UPDATE(state)
    state
}
```

- Good, because it is the most flexible option. It supports nested loops and several loop variables.
- Good, because process calls in closures already provide most of the runtime support.
- Bad, because it brings back statements that the strict syntax removed, either everywhere or only in certain closures.
- Bad, because the loop state is any variable that the body happens to reassign.

### 4. `iterate` operator

- Good, because it needs no new syntax.
- Good, because it reuses the implementation of process calls in `map`, so the graph and the completion model do not change.
- Good, because the loop state is explicit, and has one type.
- Bad, because an iteration cannot use operators or call subworkflows.

## Solution

Adopt option 4:

```nextflow
ch_samples
    .map { s -> s + SETUP(s) }
    .iterate(until: { s -> s.score >= 100 }) { s ->
        s + UPDATE(s)
    }
    .map { s -> REPORT(s) }
```

Each value of `ch_samples` is the initial state of its own loop. The closure takes the current state and returns the next one. When `until` returns true, the current state is emitted. Intermediate states are not emitted.

The operator is available on channels and dataflow values in typed workflows. On a dataflow value it runs a single loop and returns a dataflow value:

```nextflow
val_model = SETUP().iterate(until: { m -> m.score >= 100 }) { m -> UPDATE(m) }
```

**Options**

- `until`: closure that takes the current state and returns true when the loop should stop. It is evaluated before each iteration, so an initial state that already meets the condition is emitted unchanged.
- `maxIterations`: the maximum number of iterations. When it is reached, the last state is emitted, as if the condition had been met.

Both are optional. With only `maxIterations`, the loop runs a fixed number of times.

The behavior is equivalent to:

```groovy
def state = initial
def i = 0
while( !(until && until(state)) && !(maxIterations != null && i >= maxIterations) ) {
    state = step(state)
    i++
}
emit(state)
```

## Rationale & discussion

### Example: updating a model until it is good enough

This workflow creates a model and updates it until its score reaches 100. With a feedback channel, both processes send their output to a topic, which is also the input of `Model`:

```nextflow
ch_updates = channel.topic('model-updates')
    .map { json -> json as Path }
    .until { model -> score(model) >= 100 }

Setup()
Model(ch_updates)
```

The loop is only visible by noticing that `Model` writes to the topic that it reads from, and the final model has to be recovered separately. With `iterate`:

```nextflow
Setup()
    .iterate(until: { model -> score(model) >= 100 }) { model -> Model(model) }
    .view { model -> "Final model: ${model.text}" }
```

`Setup()` returns a dataflow value, so this is a single loop. If `Setup` is called with a channel of samples instead, each sample gets its own loop and the rest of the workflow does not change:

```nextflow
Setup(ch_samples)
    .iterate(until: { model -> score(model) >= 100 }) { model -> Model(model) }
```

The complete script is in [`tests/iterate-run-until.nf`](../../tests/iterate-run-until.nf).

### Why `until` is an option

`until` is already an operator, so the condition could in principle be applied downstream:

```nextflow
ch_samples.iterate { s -> s + UPDATE(s) }.until { s -> s.score >= 100 }
```

This does not work, for three reasons:

- **Scope.** The `until` operator ends the whole channel at the first match. The first sample to converge would end the output for every sample.
- **Feedback.** An operator does not know what happens to the values that it emits. `iterate` would keep submitting tasks after the downstream `until` had stopped.
- **Result.** `until` emits the values before the match and drops the match itself. A loop needs the opposite: only the state that met the condition.

The condition has to be part of the operator that decides whether to run another iteration.

### Calling processes

Processes can be called in both the step and the `until` closure, for example when checking for convergence needs its own task:

```nextflow
ch_samples.iterate(until: { s -> VALIDATE(s).passed }) { s -> s + UPDATE(s) }
```

The rules are the same as for `map`. Only typed processes can be called, with plain values, and each call waits for its task. A process can be called at one place across the two closures, so a process used in both needs an alias. That one call then runs once per iteration.

If the result of the check is needed later, the process should be called in the step instead, so that its output becomes part of the state.

### Loop state

The step must return the same type that it takes, so `Channel<T>` becomes `Channel<T>`. For records, every field that the loop uses must be present in the initial state. In the example above, `SETUP` provides the first `score`, and each `UPDATE` replaces it.

There is no built-in iteration number or history of previous states. Either can be added to the state:

```nextflow
s + UPDATE(s) + record(step: s.step + 1)
```

When a file is part of the state, the output of one iteration is staged as an input of the next, under the same name. A task that writes to that name overwrites the file of the previous iteration through the staged link. The process should use `stageAs` to give the input a different name. This is not specific to `iterate`, but a loop makes it much more likely.

### Termination

A loop whose condition is never met runs until the run is stopped, and `maxIterations` is not required. Nextflow already allows workflows that do not end, for example with `channel.watchPath`.

Reaching `maxIterations` is not an error and does not log a warning. A workflow that needs to know whether a value converged can check the condition on the emitted state.

The runtime must check whether the run was stopped before each iteration. A process call already does so, but a loop that calls no process would otherwise keep running.

### Resume

Each iteration is cached like any other task. When a run is resumed, the completed iterations are restored from the cache and the loop continues from there.

If a process is not deterministic, resume replays the cached results, as it does for [agents](20260801-agent-primitive.md). Two iterations with the same inputs also share a cached result. A step that is meant to give a different result on each attempt should therefore take something that changes as an input, such as a seed or step number kept in the state.

### Execution

`iterate` extends the operator that implements process calls in `map`:

- Each loop runs on the thread pool for closures, so different values iterate concurrently and are emitted as they finish.
- The processes called in either closure are created when the operator is created. They appear once in the DAG, regardless of the number of iterations, and close when every loop has finished.
- If a failed task is ignored, the value is dropped, as in `map`.

A loop holds its thread for all of its iterations. With platform threads, long loops count towards the limit of 1,000 closures in progress across the run.

### Limitations

- **Operators and subworkflows.** An iteration works on one value and cannot scatter, gather, or call a workflow. A loop of this kind still needs a recursive workflow, so `iterate` can replace `recurse` for processes but not for workflows.
- **Parallel calls.** Calls within an iteration run in sequence. Trying 20 candidates in each iteration and keeping the best has to be done within a single task.
- **Nested loops.** `iterate` cannot be used in a closure.
- **Intermediate states.** They are not emitted. States that are needed later have to be collected in the loop state.

## Links

- Builds on [Process calls in operator closures](20261228-process-calls-in-closures.md)
- Related: [Agent primitive](20260801-agent-primitive.md)
- Related: [Typed workflows](20260310-typed-workflows.md)
