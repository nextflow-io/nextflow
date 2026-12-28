# Iterate function

- Authors: Ben Sherman
- Status: draft
- Date: 2026-12-28
- Tags: lang, dataflow, processes, static-types

## Summary

Add an `iterate` function that repeats a step on a value until a condition is met, and returns the final result. In the closure of a `map` operator, the step and the condition can call typed processes, as described in [Process calls in operator closures](20261228-process-calls-in-closures.md).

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
5. An `iterate` function that is called in `map` closures.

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

```nextflow
ch_samples
    .map { s -> s + SETUP(s) }
    .iterate(until: { s -> s.score >= 100 }) { s -> s + UPDATE(s) }
    .map { s -> REPORT(s) }
```

- Good, because it needs no new syntax.
- Good, because it reuses the implementation of process calls in `map`, so the graph and the completion model do not change.
- Good, because the loop state is explicit, and has one type.
- Good, because it is the most concise option when the source value is the whole state.
- Bad, because everything that the step needs must be carried in the state, including values that never change.
- Bad, because loops cannot be nested, conditional, or combined with other steps in the same closure.
- Bad, because it is a second operator in which processes can be called.

### 5. `iterate` function

```nextflow
ch_samples.map { s ->
    def model = iterate(SETUP(s), until: { m -> m.score >= 100 }) { m ->
        UPDATE(m, s.reads)
    }
    REPORT(s, model)
}
```

- Good, because it has the advantages of the operator: no new syntax, no change to the graph or the completion model, and an explicit state.
- Good, because the step can use variables from the enclosing closure, so the state only contains what changes.
- Good, because it composes with ordinary code. A closure can run several loops, nest them, or run them conditionally.
- Good, because `map` remains the only operator in which processes are called.
- Bad, because processes have to be allowed in some nested closures.
- Bad, because a loop on its own needs a `map` around it.
- Bad, because it adds a built-in function name, which scripts can no longer use for their own definitions.

## Solution

Adopt option 5:

```nextflow
iterate(initial, until: { state -> ... }, maxIterations: n) { state -> next_state }
```

The step takes the current state and returns the next one. When `until` returns true, the current state is returned.

**Options**

- `until`: closure that takes the current state and returns true when the loop should stop. It is evaluated before each iteration, so an initial state that already meets the condition is returned unchanged.
- `maxIterations`: the maximum number of iterations. When it is reached, the last state is returned, as if the condition had been met.

Both are optional. With only `maxIterations`, the loop runs a fixed number of times.

The behavior is equivalent to:

```groovy
def state = initial
def i = 0
while( !(until && until(state)) && !(maxIterations != null && i >= maxIterations) ) {
    state = step(state)
    i++
}
return state
```

`iterate` is an ordinary function that can be called anywhere, for example to compute a value in a function. Processes can only be called in the step and the condition when `iterate` is called in the closure of a `map` operator in a typed workflow. Each value of the channel then has its own loop, and loops run concurrently.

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
    .map { initial ->
        iterate(initial, until: { model -> score(model) >= 100 }) { model -> Model(model) }
    }
    .view { model -> "Final model: ${model.text}" }
```

`Setup()` returns a dataflow value, so this is a single loop. If `Setup` is called with a channel of samples instead, each sample gets its own loop and the rest of the workflow does not change:

```nextflow
Setup(ch_samples)
    .map { initial ->
        iterate(initial, until: { model -> score(model) >= 100 }) { model -> Model(model) }
    }
```

The complete script is in [`tests/iterate-run-until.nf`](../../tests/iterate-run-until.nf).

### Why a function

The operator was implemented first, and works well when the source value is also the loop state. In practice the two are usually different: a sample has reads and metadata that every iteration needs, and a model that each iteration replaces. With the operator, the two have to be merged into one record before the loop and carried through every iteration.

With a function, the enclosing closure keeps the sample and the state is only the model. Setup and reporting steps can be in the same closure, and control flow such as "only refine the samples that failed" is an ordinary conditional.

The operator is equivalent to calling the function in `map`, so it can be added later as a shorthand if the simple case turns out to be common:

```nextflow
ch.iterate(until: cond) { v -> step(v) }
ch.map { v0 -> iterate(v0, until: cond) { v -> step(v) } }
```

### Calling processes

Processes can be called in both the step and the `until` closure, for example when checking for convergence needs its own task:

```nextflow
iterate(SETUP(s), until: { m -> VALIDATE(m).passed }) { m -> UPDATE(m) }
```

Processes cannot be called in other nested closures, because a method that takes a closure can call it in any order, on any thread, or after the operator has completed. The closures of `iterate` are an exception because they are called in sequence, on the thread of the enclosing closure.

The compiler collects these calls together with the other calls of the enclosing `map` closure, so the rules are the same. Only typed processes can be called, with plain values, and each call waits for its task. A process can be called at one place in the whole `map` closure, including its loops, so a process that is used both before and in a loop needs an alias. A call in a loop then runs once per iteration.

If the result of the check is needed later, the process should be called in the step instead, so that its output becomes part of the state.

### Loop state

The step must return the same type that it takes, which is also the type of the result. For records, every field that the loop uses must be present in the initial state. In the example above, `SETUP` provides the first `score`, and each `UPDATE` replaces it.

There is no built-in iteration number or history of previous states. Either can be added to the state:

```nextflow
m + UPDATE(m) + record(step: m.step + 1)
```

When a file is part of the state, the output of one iteration is staged as an input of the next, under the same name. A task that writes to that name overwrites the file of the previous iteration through the staged link. The process should use `stageAs` to give the input a different name. This is not specific to `iterate`, but a loop makes it much more likely.

### Termination

A loop whose condition is never met runs until the run is stopped, and `maxIterations` is not required. Nextflow already allows workflows that do not end, for example with `channel.watchPath`.

Reaching `maxIterations` is not an error and does not log a warning. A workflow that needs to know whether a value converged can check the condition on the final state.

The runtime must check whether the run was stopped before each iteration. A process call already does so, but a loop that calls no process would otherwise keep running.

### Resume

Each iteration is cached like any other task. When a run is resumed, the completed iterations are restored from the cache and the loop continues from there.

If a process is not deterministic, resume replays the cached results, as it does for [agents](20260801-agent-primitive.md). Two iterations with the same inputs also share a cached result. A step that is meant to give a different result on each attempt should therefore take something that changes as an input, such as a seed or step number kept in the state.

### Execution

`iterate` runs in the thread of the enclosing closure. For a `map` closure that calls processes:

- The closure runs on the thread pool for closures, so the loops of different values run concurrently, and results are emitted as they finish.
- The processes called in a loop are created with the operator, like any other process called in the closure. They appear once in the DAG, regardless of the number of iterations.
- If a failed task is ignored, the loop ends and the value is dropped, even if the step catches the error.

A loop holds its thread for all of its iterations. With platform threads, long loops count towards the limit of 1,000 closures in progress across the run.

### Limitations

- **Operators and subworkflows.** An iteration works on one value and cannot scatter, gather, or call a workflow. A loop of this kind still needs a recursive workflow, so `iterate` can replace `recurse` for processes but not for workflows.
- **Parallel calls.** Calls within an iteration run in sequence. Trying 20 candidates in each iteration and keeping the best has to be done within a single task.
- **Intermediate states.** They are not returned. States that are needed later have to be collected in the loop state.
- **Name conflicts.** A script that defines a function, process, or workflow called `iterate` no longer compiles, as with any built-in function.

## Links

- Builds on [Process calls in operator closures](20261228-process-calls-in-closures.md)
- Related: [Agent primitive](20260801-agent-primitive.md)
- Related: [Typed workflows](20260310-typed-workflows.md)
