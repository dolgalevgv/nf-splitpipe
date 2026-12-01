/*
 * Donor-group SNP set: the group's donors only, sites where they are not all identical
 */
process BCFTOOLS_DONORSNPS {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'oras://community.wave.seqera.io/library/bcftools_bcftools-liftover-plugin:1.22--af2d18c55c7f30da'
        : 'community.wave.seqera.io/library/bcftools_bcftools-liftover-plugin:1.22--cfe0fc346e84b7b3'}"

    input:
    tuple val(meta), val(vcf_ids)
    tuple val(meta2), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"), emit: vcf
    tuple val("${task.process}"), val('bcftools'), eval("bcftools --version | sed '1!d;s/.* //'"), topic: versions, emit: versions_bcftools

    script:
    """
    bcftools view --threads ${task.cpus} -s ${vcf_ids.join(',')} -Ou ${vcf} \\
        | bcftools view \\
            -e 'N_PASS(GT="mis") > 0 || N_PASS(GT="RR") == N_SAMPLES || N_PASS(GT="AA") == N_SAMPLES || N_PASS(GT="het") == N_SAMPLES' \\
            -Oz -o ${meta.id}.vcf.gz --write-index=tbi
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi
    """
}
