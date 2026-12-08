process MAKE_CELL_TABLE {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b5/b56d90ee54d4885e68071cfd91a1a5ed88b7f78ffcefd2c5023cf7af1c28c6b7/data'
        : 'community.wave.seqera.io/library/python_anndata_pandas_scipy:dc7de30d9066ff8c'}"

    input:
    path comb                 // split-pipe comb output dir
    path samples              // --samples sheet
    path groups               // donor groups table
    path libraries            // library_index, library

    output:
    path 'cells.tsv', emit: cells
    tuple val("${task.process}"), val('pandas'), eval("python -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    script:
    """
    make_cell_table.py \\
        --comb ${comb} \\
        --samples ${samples} \\
        --groups ${groups} \\
        --libraries ${libraries} \\
        --out cells.tsv
    """

    stub:
    """
    printf 'cell_id\\tsample\\tspecies\\tlibrary_index\\tlibrary\\tdonor_group\\tdemux\\n' > cells.tsv
    """
}
