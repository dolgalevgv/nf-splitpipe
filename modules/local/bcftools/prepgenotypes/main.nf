/*
 * Donor genotypes -> SNP set in split-pipe BAM coordinates:
 *   keep the run's donors -> filter (imputation quality, biallelic SNVs)
 *   -> genotypes with max(GP) < min_gp set to missing (sites are dropped per donor group, BCFTOOLS_DONORSNPS);
 *      done before liftover, so GP never needs reordering; skipped if the VCF has no FORMAT/GP
 *   -> keep FORMAT/GT only (all Demuxalot reads) -> drop sites where all called donors share a genotype
 *   -> [liftover to the alignment build, if a chain is given]
 *   -> drop REF mismatches -> add the split-pipe species prefix to contigs (e.g. 1 -> human_1)
 *   -> keep sites in gene bodies (introns included: Parse WT also primes with random hexamers)
 * Contig names of the VCF, chain and FASTAs are matched automatically ('chr' added/stripped, chrM <-> MT).
 */
process BCFTOOLS_PREPGENOTYPES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a0/a08933da914fc6b3650dbe842d7c2e4d95155d9a57a8c49c3756ad7248b7fc2c/data'
        : 'community.wave.seqera.io/library/bcftools_bcftools-liftover-plugin:1.22--cfe0fc346e84b7b3'}"

    input:
    tuple val(meta), path(vcf)
    val vcf_ids                          // donors of all demultiplexed groups; the VCF is cut down to these
    tuple path(src_fasta), path(chain)   // VCF build FASTA + chain to the alignment build; [] [] = no liftover
    path dst_fasta                       // alignment FASTA of the demultiplexed species
    path genome_dir                      // split-pipe genome: process/genes.gtf.gz in BAM contig names
    val filter                           // bcftools expression, e.g. 'INFO/R2>=0.8'
    val min_gp                           // genotypes with max(GP) below this are set to missing; 0 or null = off
    val contig_prefix                    // split-pipe contig prefix, e.g. 'human_' ('' with a single genome)

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"), emit: vcf
    path "${meta.id}.site_counts.tsv", emit: counts
    tuple val("${task.process}"), val('bcftools'), eval("bcftools --version | sed '1!d;s/.* //'"), topic: versions, emit: versions_bcftools

    script:
    def liftover = src_fasta && chain
    """
    # Contig names of a (b)gzipped or plain FASTA
    contigs() { case "\$1" in *.gz) bgzip -dc "\$1" ;; *) cat "\$1" ;; esac | awk 'sub(/^>/, "") { print \$1 }'; }

    # Map names on stdin to the naming used in reference list \$1; unmatched names are left out
    match_names() {
        awk 'NR == FNR { ref[\$1] = 1; next }
             { c = \$1; s = c; sub(/^chr/, "", s); n = ""
               if (c in ref) n = c
               else if (s in ref) n = s
               else if (("chr" s) in ref) n = "chr" s
               else if (s == "M" && ("MT" in ref)) n = "MT"
               else if (s == "MT" && ("chrM" in ref)) n = "chrM"
               if (n != "") print c "\\t" n }' "\$1" -
    }

    # Gene bodies in BAM contig names (mkref gzips its processed GTF)
    bgzip -dc ${genome_dir}/process/genes.gtf.gz \\
        | awk -F'\\t' -v p='${contig_prefix}' '\$3 == "gene" && (p == "" || index(\$1, p) == 1) { print \$1 "\\t" \$4 "\\t" \$5 }' \\
        > genes.tsv

    # 1. this run's donors, quality filter, low-confidence genotypes -> missing, GT only,
    #    then drop sites where all called donors share a genotype (uninformative in every group)
    cat <<'EOF' > donors.txt
${vcf_ids.join('\n')}
EOF
    bcftools query -l ${vcf} > vcf_samples.txt
    missing=\$(grep -vxFf vcf_samples.txt donors.txt || true)
    if [ -n "\$missing" ]; then
        echo "ERROR: vcf_id(s) not in ${vcf}: \$(echo \$missing)" >&2
        exit 1
    fi

    gp_mask=${min_gp != null && (min_gp as BigDecimal) > 0 ? 'true' : 'false'}
    bcftools view -h ${vcf} > header.txt
    if \$gp_mask && ! grep -q '^##FORMAT=<ID=GP,' header.txt; then
        echo "WARNING: ${vcf} has no FORMAT/GP; genotype masking (--genotype_min_gp) skipped" >&2
        gp_mask=false
    fi
    bcftools view --threads ${task.cpus} -S donors.txt -m2 -M2 -v snps -i '${filter}' -Ou ${vcf} \\
        | if \$gp_mask; then bcftools +setGT -Ou - -- -t q -n . -i 'SMPL_MAX(FMT/GP)<${min_gp}'; else cat; fi \\
        | bcftools annotate -x '^FORMAT/GT' -Ou \\
        | bcftools view \\
            -e 'N_PASS(GT="RR")+N_PASS(GT="mis")==N_SAMPLES || N_PASS(GT="AA")+N_PASS(GT="mis")==N_SAMPLES || N_PASS(GT="het")+N_PASS(GT="mis")==N_SAMPLES' \\
            -Oz -o filtered.vcf.gz --write-index=tbi
    bcftools index -s filtered.vcf.gz | cut -f1 > vcf_contigs.txt
    contigs ${dst_fasta} > dst_contigs.txt

    # 2. match contig names, optional liftover
    if ${liftover}; then
        contigs ${src_fasta ?: ''} > src_contigs.txt
        match_names src_contigs.txt < vcf_contigs.txt > vcf_rename.tsv

        # chain header: field 3 = source contig, field 8 = target contig
        case "${chain ?: ''}" in *.gz) bgzip -dc ${chain ?: ''} ;; *) cat ${chain ?: ''} ;; esac > chain.txt
        awk '\$1 == "chain" { print \$3 }' chain.txt | sort -u | match_names src_contigs.txt > chain_src.tsv
        awk '\$1 == "chain" { print \$8 }' chain.txt | sort -u | match_names dst_contigs.txt > chain_dst.tsv
        awk 'FILENAME == "chain_src.tsv" { s[\$1] = \$2; next }
             FILENAME == "chain_dst.tsv" { d[\$1] = \$2; next }
             \$1 == "chain" { keep = (\$3 in s) && (\$8 in d); if (keep) { \$3 = s[\$3]; \$8 = d[\$8] } }
             keep' chain_src.tsv chain_dst.tsv chain.txt > harmonised.chain

        bcftools view -t "\$(cut -f1 vcf_rename.tsv | tr '\\n' ',' | sed 's/,\$//')" -Ou filtered.vcf.gz \\
            | bcftools annotate --rename-chrs vcf_rename.tsv -Ou \\
            | bcftools +liftover -Ou - -- -s ${src_fasta ?: ''} -f ${dst_fasta} -c harmonised.chain \\
            | bcftools sort -m 4G -T sort_tmp -Oz -o matched.vcf.gz --write-index=tbi
    else
        match_names dst_contigs.txt < vcf_contigs.txt > vcf_rename.tsv
        bcftools view -t "\$(cut -f1 vcf_rename.tsv | tr '\\n' ',' | sed 's/,\$//')" -Ou filtered.vcf.gz \\
            | bcftools annotate --rename-chrs vcf_rename.tsv -Ou \\
            | bcftools sort -m 4G -T sort_tmp -Oz -o matched.vcf.gz --write-index=tbi
    fi

    # 3. REF check, species prefix, gene bodies
    bcftools index -s matched.vcf.gz | awk -v p='${contig_prefix}' '{ print \$1 "\\t" p \$1 }' > prefix.tsv
    bcftools norm --threads ${task.cpus} --check-ref x -f ${dst_fasta} -Ou matched.vcf.gz \\
        | bcftools annotate --rename-chrs prefix.tsv -Ou \\
        | bcftools view -T genes.tsv -Oz -o ${meta.id}.vcf.gz --write-index=tbi

    {
        printf 'step\\tsites\\n'
        printf 'filtered\\t%s\\n' \$(bcftools index -n filtered.vcf.gz)
        printf 'filtered_with_missing_gt\\t%s\\n' \$(bcftools query -i 'N_PASS(GT="mis")>0' -f '.\\n' filtered.vcf.gz | wc -l)
        printf '%s\\t%s\\n' ${liftover ? 'lifted' : 'contigs_matched'} \$(bcftools index -n matched.vcf.gz)
        printf 'final\\t%s\\n' \$(bcftools index -n ${meta.id}.vcf.gz)
    } > ${meta.id}.site_counts.tsv
    """

    stub:
    """
    touch ${meta.id}.vcf.gz ${meta.id}.vcf.gz.tbi ${meta.id}.site_counts.tsv
    """
}
