process DEMUXALOT {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/81/81ca08eb004e43479ddf0321d41a2f50b438d1d3957b4144571e8e70b0d27cef/data'
        : 'community.wave.seqera.io/library/python_pysam_pandas_numpy_pruned:c4efe27607814033'}"

    input:
    tuple val(meta), path(bam), path(bai), path(vcf), path(tbi)
    path cells

    output:
    tuple val(meta), path("${meta.id}.assignments.tsv"), emit: assignments
    tuple val(meta), path("${meta.id}.posteriors.tsv.gz"), emit: posteriors
    tuple val(meta), path("${meta.id}.refined_genotypes.parquet"), emit: genotypes
    tuple val(meta), path("${meta.id}.snp_counts.tsv"), emit: snp_counts
    tuple val("${task.process}"), val('demuxalot'), eval("python -c 'import demuxalot; print(demuxalot.__version__)'"), topic: versions, emit: versions_demuxalot

    script:
    def args = task.ext.args ?: ''
    """
    run_demuxalot.py \\
        --bam ${bam} \\
        --vcf ${vcf} \\
        --cells ${cells} \\
        --group ${meta.id} \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    """
    printf 'cell_id\\tdonor_group\\tdonor\\tstatus\\tbest_guess\\tposterior\\n' > ${meta.id}.assignments.tsv
    touch ${meta.id}.posteriors.tsv.gz
    touch ${meta.id}.refined_genotypes.parquet
    printf 'cell_id\\tsnp_umis\\tsnps\\n' > ${meta.id}.snp_counts.tsv
    """
}
