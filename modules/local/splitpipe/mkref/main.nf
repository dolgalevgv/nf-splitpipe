process SPLITPIPE_MKREF {
    tag "${species.join('+')}"
    label 'process_high'

    // Proprietary Parse software: local image only (containers/splitpipe)
    container "${params.splitpipe_container}"

    input:
    // species = split-pipe genome names (contig prefix with several genomes); same order in all lists
    tuple val(species), path(fastas, stageAs: 'fasta?/*'), path(gtfs, stageAs: 'gtf?/*')

    output:
    path 'genome', emit: genome_dir
    tuple val("${task.process}"), val('split-pipe'), eval("split-pipe --version 2>&1 | grep -oE '[0-9]+(\\.[0-9]+)+' | head -1"), topic: versions, emit: versions_splitpipe

    script:
    def args = task.ext.args ?: ''
    """
    split-pipe \\
        --mode mkref \\
        --genome_name ${species.join(' ')} \\
        --fasta ${fastas.join(' ')} \\
        --genes ${gtfs.join(' ')} \\
        --output_dir genome \\
        --nthreads ${task.cpus} \\
        ${args}
    """

    stub:
    """
    mkdir -p genome/process
    touch genome/process/genes.gtf.gz
    """
}
