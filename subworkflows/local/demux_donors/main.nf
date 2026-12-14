/*
 * Genetic demultiplexing per donor group:
 *   library BAMs -> per-group BAMs (cells to demultiplex, unique reads of their species)
 *   -> merge across libraries -> group SNP set -> Demuxalot
 *   [-> cellsnp-lite -> vireo with extra donors (second caller; catches donors missing from a group)]
 */
include { SPLIT_BAM_BY_GROUP } from '../../../modules/local/splitbam'
include { SAMTOOLS_MERGE     } from '../../../modules/nf-core/samtools/merge'
include { BCFTOOLS_DONORSNPS } from '../../../modules/local/bcftools/donorsnps'
include { DEMUXALOT          } from '../../../modules/local/demuxalot'
include { CELLSNP            } from '../../../modules/local/cellsnp'
include { VIREO              } from '../../../modules/local/vireo'

workflow DEMUX_DONORS {
    take:
    ch_bam          // [ meta(id, index), bam ]          one per library
    ch_cells        // path: cells.tsv                    cells with donor_group and demux flag
    ch_vcf          // [ meta, vcf, tbi ]                 genotypes in BAM contig names
    ch_groups       // [ meta(id: donor_group), [vcf_id, ...] ]
    contig_prefix   // val: contig prefix of the demultiplexed species, e.g. 'human_'
    vireo_extra     // val: extra donors for vireo to learn, or null to skip cellsnp-lite + vireo

    main:
    SPLIT_BAM_BY_GROUP(ch_bam, ch_cells, contig_prefix)

    // <library>__<donor_group>.bam -> [ [id: donor_group], [bam, ...] ]
    ch_group_bams = SPLIT_BAM_BY_GROUP.out.bams
        .flatMap { _meta, bams -> (bams instanceof List ? bams : [bams]) }
        .map { bam -> [[id: bam.baseName.split('__')[-1]], bam] }
        .groupTuple()
        .map { meta, bams -> [meta, bams, []] }

    SAMTOOLS_MERGE(ch_group_bams, [[:], [], [], []], 'bai')

    BCFTOOLS_DONORSNPS(ch_groups, ch_vcf)

    ch_demux_input = SAMTOOLS_MERGE.out.bam
        .join(SAMTOOLS_MERGE.out.index)
        .join(BCFTOOLS_DONORSNPS.out.vcf)

    DEMUXALOT(ch_demux_input, ch_cells)

    def ch_vireo = channel.empty()
    if (vireo_extra != null) {
        CELLSNP(ch_demux_input, ch_cells)
        ch_vireo_input = CELLSNP.out.outdir
            .join(BCFTOOLS_DONORSNPS.out.vcf)
            .join(ch_groups)
            .map { meta, cellsnp, vcf, tbi, vcf_ids -> [meta, cellsnp, vcf, tbi, vcf_ids.size() + (vireo_extra as int)] }
        VIREO(ch_vireo_input)
        ch_vireo = VIREO.out.donor_ids
    }

    emit:
    assignments = DEMUXALOT.out.assignments     // [ meta(id: donor_group), assignments.tsv ]
    posteriors  = DEMUXALOT.out.posteriors
    snp_counts  = DEMUXALOT.out.snp_counts      // [ meta(id: donor_group), snp_counts.tsv ]
    vireo       = ch_vireo                      // [ meta(id: donor_group), vireo_donor_ids.tsv ], empty if skipped
}
