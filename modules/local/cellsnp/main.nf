/*
 * Allele counts per cell at the donor group's SNPs (input of vireo)
 */
process CELLSNP {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/29/29f0b079fc27dea73fb523de73c82b9d50df4beef76347df027a24343af370ed/data'
        : 'community.wave.seqera.io/library/cellsnp-lite_gawk:196dbb0e3eb9a6d6'}"

    input:
    tuple val(meta), path(bam), path(bai), path(vcf), path(tbi)
    path cells

    output:
    tuple val(meta), path("${meta.id}_cellsnp"), emit: outdir
    tuple val("${task.process}"), val('cellsnp-lite'), eval("cellsnp-lite -V 2>&1 | sed 's/^cellsnp-lite //; s/ .*//'"), topic: versions, emit: versions_cellsnp

    script:
    def args = task.ext.args ?: ''
    """
    # Cells of this group sent to demultiplexing (CB tags are comb cell IDs, see SPLIT_BAM_BY_GROUP)
    awk -F'\\t' -v g='${meta.id}' \\
        'NR == 1 { for (i = 1; i <= NF; i++) h[\$i] = i; next }
         \$h["donor_group"] == g && \$h["demux"] == "True" { print \$h["cell_id"] }' \\
        ${cells} > barcodes.tsv

    # split-pipe stores the UMI in pN
    cellsnp-lite \\
        -s ${bam} \\
        -b barcodes.tsv \\
        -R ${vcf} \\
        -O ${meta.id}_cellsnp \\
        --cellTAG CB \\
        --UMItag pN \\
        -p ${task.cpus} \\
        --gzip \\
        ${args}
    """

    stub:
    """
    mkdir ${meta.id}_cellsnp
    touch ${meta.id}_cellsnp/cellSNP.base.vcf.gz ${meta.id}_cellsnp/cellSNP.samples.tsv
    """
}
