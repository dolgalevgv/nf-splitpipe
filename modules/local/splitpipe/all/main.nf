process SPLITPIPE_ALL {
    tag "${meta.id}"
    label 'process_high'

    container "${params.splitpipe_container}"

    input:
    tuple val(meta), path(fastq_1, stageAs: 'fq1_?/*'), path(fastq_2, stageAs: 'fq2_?/*')   // lists: one entry per lane
    path genome_dir
    path sample_list                        // split-pipe --samp_list: "<sample> <wells>" per line

    output:
    tuple val(meta), path("${meta.id}"), emit: outdir
    tuple val(meta), path("${meta.id}/process/barcode_headAligned_anno.bam"), emit: bam
    path "${meta.id}.Log.final.out", emit: star_log
    tuple val("${task.process}"), val('split-pipe'), eval("split-pipe --version 2>&1 | grep -oE '[0-9]+(\\.[0-9]+)+' | head -1"), topic: versions, emit: versions_splitpipe

    script:
    def args = task.ext.args ?: ''
    """
    split-pipe \\
        --mode all \\
        --fq1 ${[fastq_1].flatten().join(' ')} \\
        --fq2 ${[fastq_2].flatten().join(' ')} \\
        --genome_dir ${genome_dir} \\
        --samp_list ${sample_list} \\
        --output_dir ${meta.id} \\
        --nthreads ${task.cpus} \\
        ${args}

    # STAR log under a unique name for MultiQC
    cp ${meta.id}/process/barcode_headLog.final.out ${meta.id}.Log.final.out
    """

    stub:
    """
    mkdir -p ${meta.id}/process
    touch ${meta.id}/process/barcode_headAligned_anno.bam
    touch ${meta.id}.Log.final.out
    """
}
