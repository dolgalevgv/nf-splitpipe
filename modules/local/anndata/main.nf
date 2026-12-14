process MAKE_ANNDATA {
    tag "${species.join('+')}"
    label 'process_medium'
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b5/b56d90ee54d4885e68071cfd91a1a5ed88b7f78ffcefd2c5023cf7af1c28c6b7/data'
        : 'community.wave.seqera.io/library/python_anndata_pandas_scipy:dc7de30d9066ff8c'}"

    input:
    path comb                   // split-pipe comb output dir
    path samples                // --samples sheet
    path donors                 // --donors sheet, or []
    path groups                 // donor groups table
    path cells                  // cells.tsv
    path assignments            // Demuxalot <group>.assignments.tsv, or []
    path vireo                  // vireo <group>.vireo_donor_ids.tsv, or []
    val species                 // genome species names

    output:
    path '*.h5ad',               emit: h5ad
    path 'donor_counts.tsv',     emit: donor_counts
    path 'cell_metadata.tsv.gz', emit: cell_metadata
    tuple val("${task.process}"), val('anndata'), eval("python -c 'import anndata; print(anndata.__version__)'"), topic: versions, emit: versions_anndata

    script:
    def donors_arg = donors ? "--donors ${donors}" : ''
    def assignments_arg = assignments ? "--assignments ${assignments}" : ''
    def vireo_arg = vireo ? "--vireo ${vireo}" : ''
    """
    make_anndata.py \\
        --comb ${comb} \\
        --samples ${samples} \\
        --groups ${groups} \\
        --cells ${cells} \\
        --species ${species.join(' ')} \\
        ${donors_arg} \\
        ${assignments_arg} \\
        ${vireo_arg}
    """

    stub:
    """
    touch ${species.collect { sp -> "${sp}.h5ad" }.join(' ')} donor_counts.tsv cell_metadata.tsv.gz
    """
}
