#!/usr/bin/env nextflow

nextflow.enable.types = true

process Setup {
    output:
    file('start.json')

    script:
    '''
    echo '{ "step": 0, "score": 0 }' > start.json
    '''
}

process Model {
    input:
    model: Path

    stage:
    stageAs model, 'start.json'

    output:
    file('updated.json')

    script:
    '''
    #!/usr/bin/env python3
    import json
    import random

    with open('start.json') as f:
        data = json.load(f)

    updated = {
        'step': data['step'] + 1,
        'score': data['score'] + random.randint(10, 30)
    }

    with open('updated.json', 'w') as f:
        json.dump(updated, f)
    '''
}

def score(model: Path) -> Integer {
    def data = new groovy.json.JsonSlurper().parseText(model.text) as Map
    data.score as Integer
}

workflow {
    Setup()
        .map { initial ->
            iterate(initial, until: { model -> score(model) >= 100 }) { model -> Model(model) }
        }
        .view { model -> "Final model: ${model.text}" }
}
