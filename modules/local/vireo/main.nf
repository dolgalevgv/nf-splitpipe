/*
 * vireo with the group's donor genotypes plus extra donors learned from the data:
 * cells of a donor missing from the donor list go to an extra donor instead of doublet/unassigned
 */
process VIREO {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a9/a92d193b11c18a3202948fe8b546cc5fdfb2e35c4a4b868f9bf84abc70585258/data'
        : 'community.wave.seqera.io/library/vireosnp_gzip:5ec2f03519fefa26'}"

    input:
    tuple val(meta), path(cellsnp), path(vcf), path(tbi), val(n_donors)   // n_donors = genotyped + extra

    output:
    tuple val(meta), path("${meta.id}_vireo"), emit: outdir
    tuple val(meta), path("${meta.id}.vireo_donor_ids.tsv"), emit: donor_ids
    tuple val("${task.process}"), val('vireo'), eval("python -c 'import vireoSNP; print(vireoSNP.__version__)'"), topic: versions, emit: versions_vireo

    script:
    def args = task.ext.args ?: ''
    """
    vireo \\
        -c ${cellsnp} \\
        -d ${vcf} \\
        -t GT \\
        -N ${n_donors} \\
        -o ${meta.id}_vireo \\
        -p ${task.cpus} \\
        ${args}

    cp ${meta.id}_vireo/donor_ids.tsv ${meta.id}.vireo_donor_ids.tsv
    """

    stub:
    """
    mkdir ${meta.id}_vireo
    printf 'cell\\tdonor_id\\tprob_max\\tprob_max_doublet\\tn_vars\\tbest_singlet\\tbest_doublet\\tdoublet_logLikRatio\\n' > ${meta.id}.vireo_donor_ids.tsv
    """
}
