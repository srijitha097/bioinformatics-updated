nextflow.enable.dsl = 2

params.root = launchDir.toString()
params.outdir = 'results/nextflow'
params.sample = 'all'

process VERIFY {
    cache false
    cpus 1
    memory '1 GB'

    input:
    path ingest

    output:
    path 'verified_inputs.json'

    script:
    """
    python "${ingest}" --root "${params.root}" --output verified_inputs.json
    """
}

process ANALYZE {
    cache 'deep'
    cpus 4
    memory '10 GB'
    publishDir params.outdir, mode: 'copy', overwrite: true, failOnError: true

    input:
    path verified
    path analysis
    path ingest
    path config
    path schema
    val sample_id

    output:
    path 'outputs'

    script:
    """
    export OMP_NUM_THREADS=${task.cpus}
    export OPENBLAS_NUM_THREADS=${task.cpus}
    export NUMBA_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}
    python "${analysis}" --root "${params.root}" --verified "${verified}" --config "${config}" --sample "${sample_id}" --output outputs
    """
}

workflow {
    if (!(params.sample ==~ /all|patient[0-9]+_(ip|peak)_(neg|pos)/)) {
        error "Invalid sample ID: ${params.sample}"
    }
    def ingest = file("${params.root}/scripts/ingest.py", checkIfExists: true)
    def analysis = file("${params.root}/scripts/analyze.py", checkIfExists: true)
    def config = file("${params.root}/config/analysis.json", checkIfExists: true)
    def schema = file("${params.root}/database/schema.sql", checkIfExists: true)
    ANALYZE(VERIFY(ingest), analysis, ingest, config, schema, params.sample)
}
