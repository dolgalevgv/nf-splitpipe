#!/usr/bin/env nextflow
/*
================================================================================
    nf-splitpipe
    Parse Biosciences split-pipe with genetic demultiplexing per donor group
================================================================================
*/
include { SPLITPIPE } from './workflows/splitpipe'
include {
    readGenomes ; readLibraries ; readDonors ; readSamples ; checkMetadataColumns ;
    resolveDonorGroups ; groupsTable ; librariesTable ; sampleListTable
} from './subworkflows/local/utils_inputs'

workflow {
    // Sheets are read and checked at launch
    def genomes   = readGenomes(params.genomes)
    def libraries = readLibraries(params.libraries)
    def donors    = readDonors(params.donors, genomes)
    def samples   = readSamples(params.samples, donors, params.donor_group)
    checkMetadataColumns(samples, donors)
    def plan      = resolveDonorGroups(samples, donors, params.donor_group, params.vcf as boolean)

    if (!params.vcf_fasta != !params.vcf_chain) {
        error("--vcf_fasta and --vcf_chain must be given together (liftover)")
    }
    // Command-line params arrive as strings: check the text, not the type
    def min_gp = params.genotype_min_gp
    if (min_gp != null && !(min_gp.toString().isBigDecimal() && (min_gp as BigDecimal) >= 0 && (min_gp as BigDecimal) <= 1)) {
        error("--genotype_min_gp must be a number between 0 and 1, 0 to disable (got '${min_gp}')")
    }

    // Genetic demultiplexing: species with several donors in a group (at most one species)
    def demux_species = plan.find { row -> row.mode == 'demux' }?.species
    def contig_prefix = demux_species && genomes.size() > 1 ? "${demux_species}_" : ''
    def demux_fasta   = demux_species ? file(genomes.find { row -> row.species == demux_species }.fasta, checkIfExists: true) : []

    SPLITPIPE(
        channel.value([
            genomes.collect { row -> row.species },
            genomes.collect { row -> file(row.fasta, checkIfExists: true) },
            genomes.collect { row -> file(row.gtf, checkIfExists: true) },
        ]),
        channel.fromList(libraries),
        channel.of(sampleListTable(samples)).collectFile(name: 'sample_list.txt').first(),
        channel.value(file(params.samples)),
        channel.value(params.donors ? file(params.donors) : []),
        channel.of(groupsTable(plan)).collectFile(name: 'donor_groups.tsv').first(),
        channel.of(librariesTable(libraries)).collectFile(name: 'libraries.tsv').first(),
        channel.fromList(plan.findAll { row -> row.mode == 'demux' }.collect { row -> [[id: row.donor_group], row.vcf_ids] }),
        demux_species ? channel.value([[id: 'genotypes'], file(params.vcf, checkIfExists: true)]) : channel.empty(),
        channel.value(params.vcf_chain ? [file(params.vcf_fasta, checkIfExists: true), file(params.vcf_chain, checkIfExists: true)] : [[], []]),
        channel.value(demux_fasta),
        demux_species,
        contig_prefix,
        genomes.collect { row -> row.species },
    )
}
