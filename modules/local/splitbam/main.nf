process SPLIT_BAM_BY_GROUP {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/46/469b47b5ffb99a7e8f259abe64799a2581b63bdabd969b66614be91b9cf660ed/data'
        : 'community.wave.seqera.io/library/python_pysam_samtools:f6f1141a4141524e'}"

    input:
    tuple val(meta), path(bam)          // meta.index = N in the comb cell ID suffix __s<N>
    path cells
    val contig_prefix                   // contig prefix of the demultiplexed species, e.g. 'human_'

    output:
    tuple val(meta), path("*.bam"), optional: true, emit: bams     // <library>__<donor_group>.bam, coordinate-sorted
    tuple val("${task.process}"), val('pysam'), eval("python -c 'import pysam; print(pysam.__version__)'"), topic: versions, emit: versions_pysam
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), topic: versions, emit: versions_samtools

    script:
    """
    split_bam_by_group.py \\
        --bam ${bam} \\
        --cells ${cells} \\
        --library-index ${meta.index} \\
        --contig-prefix '${contig_prefix}' \\
        --outdir unsorted \\
        --threads ${task.cpus}

    for f in unsorted/*.bam; do
        [ -e "\$f" ] || continue
        samtools sort -@ ${task.cpus} -m 2G -T sort_tmp -o "${meta.id}__\$(basename \$f)" "\$f"
    done
    rm -r unsorted
    """

    stub:
    """
    touch ${meta.id}__group1.bam
    """
}
