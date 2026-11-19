nextflow.enable.types = true

include { A } from './a'
include { A ; B as C } from './ab'
include {
    D
    E as F
} from "./de"
