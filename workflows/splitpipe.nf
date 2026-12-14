/*
================================================================================
    split-pipe (one or more species) -> genetic demultiplexing per donor group
================================================================================
*/
include { SPLITPIPE_MKREF        } from '../modules/local/splitpipe/mkref'
include { SPLITPIPE_ALL          } from '../modules/local/splitpipe/all'
include { SPLITPIPE_COMB         } from '../modules/local/splitpipe/comb'
include { MAKE_CELL_TABLE        } from '../modules/local/celltable'
include { BCFTOOLS_PREPGENOTYPES } from '../modules/local/bcftools/prepgenotypes'
include { DEMUX_DONORS           } from '../subworkflows/local/demux_donors'
include { MAKE_ANNDATA           } from '../modules/local/anndata'
include { MAKE_QC_REPORT         } from '../modules/local/qcreport'
include { MULTIQC                } from '../modules/nf-core/multiqc'

workflow SPLITPIPE {
    take:
    ch_genome_input     // [ [species, ...], [fasta, ...], [gtf, ...] ]
    ch_libraries        // [ meta(id, index), [fastq_1, ...], [fastq_2, ...] ]   index = N in cell IDs (__s<N>)
    ch_sample_list      // path: split-pipe --samp_list
    ch_samples          // path: --samples sheet
    ch_donors           // path: --donors sheet, or []
    ch_groups           // path: donor groups table (one row per group and species)
    ch_library_table    // path: library_index, library
    ch_demux_groups     // [ meta(id: donor_group), [vcf_id, ...] ]   groups needing genetic demultiplexing
    ch_vcf              // [ meta, vcf ]
    ch_liftover         // [ vcf_fasta, chain ], or [ [], [] ]
    ch_demux_fasta      // path: alignment FASTA of the demultiplexed species
    demux_species       // val: species to demultiplex, or null
    contig_prefix       // val: split-pipe contig prefix of that species ('' with a single genome)
    species             // val: all genome species names

    main:
    SPLITPIPE_MKREF(ch_genome_input)
    SPLITPIPE_ALL(ch_libraries, SPLITPIPE_MKREF.out.genome_dir, ch_sample_list)

    ch_library_dirs = SPLITPIPE_ALL.out.outdir
        .toSortedList { a, b -> a[0].index <=> b[0].index }
        .map { items -> items.collect { item -> item[1] } }

    SPLITPIPE_COMB(ch_library_dirs)

    MAKE_CELL_TABLE(SPLITPIPE_COMB.out.outdir, ch_samples, ch_groups, ch_library_table)

    //
    // Genetic demultiplexing (only if some donor group has several donors of a species)
    //
    def ch_assignments = channel.empty()
    def ch_snp_counts  = channel.empty()
    def ch_vireo       = channel.empty()
    if (demux_species) {
        BCFTOOLS_PREPGENOTYPES(
            ch_vcf,
            ch_demux_groups.flatMap { _meta, ids -> ids }.unique().toSortedList(),
            ch_liftover,
            ch_demux_fasta,
            SPLITPIPE_MKREF.out.genome_dir,
            params.genotype_filter,
            params.genotype_min_gp,
            contig_prefix,
        )
        DEMUX_DONORS(
            SPLITPIPE_ALL.out.bam,
            MAKE_CELL_TABLE.out.cells,
            BCFTOOLS_PREPGENOTYPES.out.vcf,
            ch_demux_groups,
            contig_prefix,
            params.skip_vireo ? null : params.vireo_extra_donors,
        )
        ch_assignments = DEMUX_DONORS.out.assignments
        ch_snp_counts  = DEMUX_DONORS.out.snp_counts
        ch_vireo       = DEMUX_DONORS.out.vireo
    }

    //
    // AnnData objects (raw counts + metadata; analysis happens downstream)
    //
    MAKE_ANNDATA(
        SPLITPIPE_COMB.out.outdir,
        ch_samples,
        ch_donors,
        ch_groups,
        MAKE_CELL_TABLE.out.cells,
        ch_assignments.map { _meta, tsv -> tsv }.collect().ifEmpty([]),
        ch_vireo.map { _meta, tsv -> tsv }.collect().ifEmpty([]),
        species,
    )

    MAKE_QC_REPORT(
        SPLITPIPE_COMB.out.outdir,
        MAKE_ANNDATA.out.cell_metadata,
        ch_groups,
        ch_snp_counts.map { _meta, tsv -> tsv }.collect().ifEmpty([]),
        species,
    )

    //
    // Software versions (from the `versions` topic) + MultiQC
    //
    ch_versions_yml = channel.topic('versions')
        .map { process, tool, version -> [process.tokenize(':')[-1], "  ${tool}: ${version}".toString()] }
        .unique()
        .groupTuple()
        .map { process, lines -> "${process}:\n${lines.sort().join('\n')}" }
        .mix(channel.of("Workflow:\n  Nextflow: ${workflow.nextflow.version}\n  ${workflow.manifest.name}: ${workflow.manifest.version}"))
        .collectFile(name: 'software_versions_mqc_versions.yml', storeDir: "${params.outdir}/pipeline_info", newLine: true)

    ch_multiqc_files = SPLITPIPE_ALL.out.star_log
        .mix(MAKE_QC_REPORT.out.mqc.flatten(), ch_versions_yml)
        .collect()

    MULTIQC(ch_multiqc_files.map { files -> [[id: 'multiqc'], files, [file(params.multiqc_config)], [], [], []] })

    emit:
    h5ad         = MAKE_ANNDATA.out.h5ad
    donor_counts = MAKE_ANNDATA.out.donor_counts
    multiqc      = MULTIQC.out.report
}
