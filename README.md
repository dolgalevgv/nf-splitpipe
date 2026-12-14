# nf-splitpipe

Parse Biosciences **split-pipe** on one or more species (e.g. human + mouse), followed by
**genetic demultiplexing per donor group** with Demuxalot (plus vireo as a second caller). The pipeline stops at raw-count AnnData
objects plus QC; clustering, annotation and DGE happen downstream.

```
genomes ─► split-pipe mkref ─┐
libraries ─► split-pipe all (one job per library) ─► split-pipe comb ─► cell table (sample, species, donor group)
                                     │                                        │
vcf ─► filter ─► [liftover] ─► species contig names ─► gene bodies           │
                                     │                                        ▼
                                     └─► split BAM by donor group ─► merge libraries
                                         donor-group SNPs ─────────► Demuxalot (groups with >1 donor of a species)
                                                                     └─► [cellsnp-lite ─► vireo, +extra donors]
                                                                              │
                          <species>.h5ad / donor counts (single-donor groups assigned directly) ◄┘ ─► MultiQC
```

## Usage

```bash
nextflow run . -profile apptainer,slurm \
    --libraries libraries.csv --genomes genomes.csv --samples samples.csv --donors donors.csv \
    --vcf cohort.hg19.vcf.gz --vcf_fasta hg19.fa --vcf_chain GRCh37_to_GRCh38.chain.gz \
    --donor_group village \
    --outdir results
```

Adjust `process.resourceLimits` in [conf/base.config](conf/base.config) to your nodes. The split-pipe
reference is built in every run; reuse it with `-resume`. All sheets are checked at launch, before
any job is submitted.

## Inputs

All sheets are CSV files with a header row. Examples are in [assets/](assets/).

### `--libraries`: FASTQs per library

| Column | |
|---|---|
| `library` | library (sublibrary) name. Repeat it on several rows for several FASTQ pairs (lanes) |
| `fastq_1` | R1 FASTQ |
| `fastq_2` | R2 FASTQ, optional: derived from `fastq_1` by replacing the last `_R1` before `_001` / the extension (`x_R1_001.fastq.gz` -> `x_R2_001.fastq.gz`). The run stops if that file does not exist |

Libraries are sorted by name. The position in that order is `N` in split-pipe's combined cell IDs
(`<barcode>__s<N>`); the cell metadata also carries the `library` name, so the suffix never needs decoding.
At least two libraries are needed (split-pipe `comb`).

### `--genomes`: alignment references

| Column | |
|---|---|
| `species` | species name, used as the split-pipe genome name. With several genomes, split-pipe prefixes every contig with it (`human_1`) |
| `fasta` | genome FASTA, uncompressed or bgzipped (bcftools needs random access for the demultiplexed species) |
| `gtf` | annotation |

### `--donors`: donors and their metadata (optional)

| Column | |
|---|---|
| `donor` | donor name |
| `species` | one of the `--genomes` species |
| `vcf_id` | sample ID in the VCF, optional (default: `donor`) |
| any other | donor-level metadata, added to the cell metadata of the cells assigned to the donor |

Donors without genotypes (e.g. a mouse astrocyte batch) can be listed too: when a sample has a single
donor of a species, its cells of that species are assigned to that donor directly.

### `--samples`: round-1 wells per sample

| Column | |
|---|---|
| `sample` | sample name (split-pipe sample) |
| `wells` | round-1 wells, see below |
| `donors` | donors in the sample, separated by `;` (optional) |
| any other | sample-level covariates, added to the cell metadata |

**Wells** follow split-pipe's syntax, with `;` instead of `,` between blocks:

| Spec | Wells |
|---|---|
| `A5` | a single well |
| `A1-A6` | a range **in row order**: `A1-B6` is A1..A12 plus B1..B6, not a block |
| `A1:B6` | a **rectangle**: A1..A6 plus B1..B6 |
| `A1-A6;B2;C1:D3` | several blocks |

### Donor groups

Samples that are demultiplexed together form a donor group:

- `--donor_group <column>`: samples with the same value in that `--samples` column (e.g. `village`).
  All samples of a group must list the same donors; the run stops otherwise.
- default: samples with identical donor lists, named `group1`, `group2`, ... in order of appearance.

Within a group, each species is handled separately: several donors -> Demuxalot; one donor -> direct
assignment. Genetic demultiplexing needs `--vcf` and works for one species per run.

### Genotypes

| Param | |
|---|---|
| `--vcf` | donor genotypes (one VCF with all donors; other samples are allowed and dropped first) |
| `--vcf_fasta`, `--vcf_chain` | given together: the VCF is lifted over from that build to the `--genomes` build of the demultiplexed species |
| `--genotype_filter` | bcftools expression applied first (default `INFO/R2>=0.8`; biallelic SNVs only) |
| `--genotype_min_gp` | a donor's genotype is set to missing when its highest genotype probability (`FORMAT/GP`) is below this (default `0.9`; `0` disables). Sites where any donor of a group is missing are left out of that group's SNP set. Skipped with a warning if the VCF has no `GP` |

### Second caller: vireo

| Param | |
|---|---|
| `--skip_vireo` | skip cellsnp-lite + vireo (default `false`) |
| `--vireo_extra_donors` | donors vireo learns from the data on top of each group's genotyped donors (default `1`) |

For each donor group, cellsnp-lite counts alleles per cell at the group's SNPs and vireo assigns the cells
to the group's genotyped donors plus `--vireo_extra_donors` donors without genotypes. Cells of a donor
missing from a group's donor list (or with wrong genotypes) then form an extra donor instead of
being called doublets or unassigned, as they are with Demuxalot. Demuxalot's calls stay the `donor` column;
vireo's calls are added as `vireo_*` columns and compared in the MultiQC report.

Contig names of the VCF, chain and FASTAs are matched automatically (`chr` added/stripped, `chrM` <-> `MT`).

The VCF is cut down to the donors of the demultiplexed groups (the run stops if a `vcf_id` is missing),
and only `GT` is kept after masking (Demuxalot reads nothing else). Sites where all called donors share a
genotype are dropped before liftover, since they cannot separate donors in any group.

### Names

Sample, donor, species and donor-group names must not contain `+`, `__`, `;`, `,` or spaces.
Columns of `--samples` and `--donors` must not clash with each other or with columns written by the
pipeline (`sample`, `species`, `library`, `donor`, `donor_group`, `demux_*`, `vireo_*`, split-pipe count and barcode columns).

## Outputs

| Path | Content |
|---|---|
| `reference/`, `splitpipe/sublibraries/`, `splitpipe/combined/` | split-pipe output |
| `genotypes/` | genotypes in split-pipe contig names with site counts per step; `donor_groups/` SNP sets per group |
| `demux/cells.tsv` | all cells: sample, species, library, donor group, demux flag |
| `demux/<donor_group>/` | Demuxalot assignments, posteriors, refined genotypes, SNP coverage per cell (`snp_counts.tsv`: UMIs covering a SNP, distinct SNPs); `<donor_group>_vireo/`: vireo output (`donor_ids.tsv`, learned genotypes `GT_donors.vireo.vcf.gz`, ...) |
| `anndata/<species>.h5ad` | cells × genes of each species, raw counts. `obs`: split-pipe metadata, `library`, sample covariates, `donor_group`, `donor` (name / `doublet` / `unassigned` / empty), donor metadata, `demux_status`, `demux_best_guess`, `demux_posterior`; with vireo: `vireo_donor` (name / `extra<N>` / `doublet` / `unassigned`), `vireo_best_singlet`, `vireo_best_doublet`, `vireo_prob_max`, `vireo_prob_doublet`, `vireo_n_vars`. Doublets and unassigned cells are flagged, not removed; species multiplets are left out |
| `anndata/cell_metadata.tsv.gz` | `obs` of all cells, species multiplets included |
| `anndata/donor_counts.tsv` | cells per (sample, species) × donor |
| `multiqc/`, `pipeline_info/` | MultiQC report (see below), software versions, execution reports |

### MultiQC report

| Section | Content | Source |
|---|---|---|
| General statistics | cells, reads, reads per cell, sequencing saturation, median transcripts and genes per cell of each species | `combined/<sample>/report/sample_all_stats.csv` |
| split-pipe: barcode rank | transcripts per barcode, ranked, one line per sample (log-log) | `combined/<sample>/report/tscp_counts.csv` |
| split-pipe: saturation | median transcripts / genes per cell when subsampling reads, per species; one curve per sample and sublibrary, a sample's curves share its colour | `combined/<sample>/report/{tscp,gene}_counts_subsampled.csv` |
| split-pipe: cells per well | plate heatmaps for barcoding rounds 1–3, all samples together | `bc{1,2,3}_well` in `cell_metadata.tsv.gz` |
| STAR | alignment statistics per sublibrary | `barcode_headLog.final.out` |
| Donor demultiplexing: cells per sample | one bar per sample, ordered by donor group: donors (one hue per donor group, lighter / darker per donor; hover for names), doublets, unassigned, other genomes, species multiplets | `cell_metadata.tsv.gz` |
| Donor demultiplexing: cells per sample: vireo | the same with the vireo calls; extra donors in orange | `cell_metadata.tsv.gz` |
| Donor demultiplexing: Demuxalot vs vireo | per donor group (buttons): one bar per Demuxalot call (donor, doublet, unassigned), split by the vireo call of the same cells | `cell_metadata.tsv.gz` |
| Donor demultiplexing: doublet partners | per donor group (buttons): Demuxalot doublets per donor, split by the other donor of the pair. One donor in most pairs points to a problem with that donor or a missing donor | `cell_metadata.tsv.gz` |
| Donor demultiplexing: posteriors | distribution of the best posterior per sample | `cell_metadata.tsv.gz` |
| Donor demultiplexing: summary | per sample: cells demultiplexed, % singlets / doublets / unassigned, median posterior, SNP UMIs and SNPs per cell; with vireo: % singlets / doublets / extra donors, agreement with Demuxalot | `cell_metadata.tsv.gz`, `snp_counts.tsv` |

The sections are built by [bin/make_qc_report.py](bin/make_qc_report.py) as MultiQC custom content.
Donor names are not printed on the bars (MultiQC bar plots have no segment labels); hover over a segment.

## Containers

- split-pipe: local Apptainer image (proprietary).
- Everything else: Seqera Containers / nf-core module images, pulled automatically.

## Layout (nf-core style)

`main.nf` (reads and checks the sheets with [subworkflows/local/utils_inputs](subworkflows/local/utils_inputs/main.nf))
→ `workflows/splitpipe.nf` → `subworkflows/local/demux_donors` → `modules/{local,nf-core}`.
Tool arguments and publishing live in [conf/modules.config](conf/modules.config); versions are
collected from the `versions` topic into `pipeline_info/software_versions_mqc_versions.yml`.
