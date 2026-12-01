process SPLITPIPE_COMB {
    label 'process_high'

    container "${params.splitpipe_container}"

    input:
    // Order matters: cell IDs get the suffix __s<N>, N = position in this list
    path sublibraries

    output:
    path 'combined', emit: outdir
    tuple val("${task.process}"), val('split-pipe'), eval("split-pipe --version 2>&1 | grep -oE '[0-9]+(\\.[0-9]+)+' | head -1"), topic: versions, emit: versions_splitpipe

    script:
    def args = task.ext.args ?: ''
    """
    split-pipe \\
        --mode comb \\
        --sublibraries ${sublibraries.join(' ')} \\
        --output_dir combined \\
        --nthreads ${task.cpus} \\
        ${args}
    """

    stub:
    """
    mkdir combined
    """
}
