/*
 * MultiQC sections: split-pipe report figures (general stats, barcode rank, saturation, cells per well)
 * and donor demultiplexing (cells per sample, summary, posteriors, doublet partners, vireo comparison)
 */
process MAKE_QC_REPORT {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b5/b56d90ee54d4885e68071cfd91a1a5ed88b7f78ffcefd2c5023cf7af1c28c6b7/data'
        : 'community.wave.seqera.io/library/python_anndata_pandas_scipy:dc7de30d9066ff8c'}"

    input:
    path comb                   // split-pipe comb output dir
    path cells                  // cell_metadata.tsv.gz from MAKE_ANNDATA
    path groups                 // donor groups table
    path snp_counts             // Demuxalot <group>.snp_counts.tsv, or []
    val species                 // genome species names

    output:
    path '*_mqc.json', emit: mqc
    tuple val("${task.process}"), val('pandas'), eval("python -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    script:
    def snp_arg = snp_counts ? "--snp-counts ${snp_counts}" : ''
    """
    make_qc_report.py \\
        --comb ${comb} \\
        --cells ${cells} \\
        --groups ${groups} \\
        --species ${species.join(' ')} \\
        ${snp_arg}
    """

    stub:
    """
    echo '{}' > splitpipe_general_stats_mqc.json
    """
}
