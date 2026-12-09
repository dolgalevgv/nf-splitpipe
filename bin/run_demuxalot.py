#!/usr/bin/env python3
"""Assign the cells of one donor group to donors with Demuxalot.

Steps: count SNP-covering molecules -> refine donor genotypes from the data (EM)
-> posteriors over donors and donor pairs (doublets).

Outputs:
  <group>.assignments.tsv        cell_id, donor_group, donor, status, best_guess, posterior
                                  donor / best_guess are VCF sample IDs
                                  status: singlet | doublet | unassigned (posterior < --min-posterior)
  <group>.posteriors.tsv.gz      full posterior matrix (cells x donors and donor pairs)
  <group>.refined_genotypes.parquet
  <group>.snp_counts.tsv          cell_id, snp_umis (UMIs covering >= 1 SNP), snps (distinct SNPs covered)
"""
import argparse
import functools

import numpy as np
import pandas as pd
import pysam
from demuxalot import BarcodeHandler, Demultiplexer, ProbabilisticGenotypes, count_snps
from demuxalot.cellranger_specific import parse_read


def snp_counts(snps, barcode_handler, barcodes) -> pd.DataFrame:
    """Per cell: UMIs with at least one SNP call, and distinct SNP positions covered."""
    parts = []
    for chrom, calls in snps.items():
        molecules = calls.molecules[: calls.n_molecules]
        snp_calls = calls.snp_calls[: calls.n_snp_calls]
        parts.append(pd.DataFrame({
            "cb": molecules["compressed_cb"][snp_calls["molecule_index"]],
            "umi": snp_calls["molecule_index"],
            "chrom": chrom,
            "pos": snp_calls["snp_position"],
        }))
    calls = pd.concat(parts) if parts else pd.DataFrame(columns=["cb", "umi", "chrom", "pos"])
    # molecule indexes are per chromosome
    per_cell = pd.DataFrame({
        "snp_umis": calls[["cb", "chrom", "umi"]].drop_duplicates().groupby("cb").size(),
        "snps": calls[["cb", "chrom", "pos"]].drop_duplicates().groupby("cb").size(),
    })
    per_cell.index = [barcode_handler.ordered_barcodes[int(i)] for i in per_cell.index]
    return (
        per_cell.reindex(sorted(barcodes), fill_value=0)
        .astype(np.int64)
        .rename_axis("cell_id")
        .reset_index()
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", required=True, help="donor-group BAM, coordinate-sorted and indexed")
    ap.add_argument("--vcf", required=True, help="genotypes of the group's donors")
    ap.add_argument("--cells", required=True, help="TSV from make_cell_table.py")
    ap.add_argument("--group", required=True, help="donor group")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--umi-tag", default="pN", help="split-pipe stores the UMI in pN")
    ap.add_argument("--doublet-prior", type=float, default=0.1)
    ap.add_argument("--min-posterior", type=float, default=0.9)
    ap.add_argument("--genotype-prior-strength", type=float, default=100.0)
    args = ap.parse_args()

    cells = pd.read_csv(args.cells, sep="\t", dtype=str)
    barcodes = cells.loc[(cells["donor_group"] == args.group) & (cells["demux"] == "True"), "cell_id"]
    barcode_handler = BarcodeHandler(barcodes, tag="CB")

    # Demuxalot requires sorted names; add_vcf matches VCF samples by name
    donors = sorted(pysam.VariantFile(args.vcf).header.samples)
    genotypes = ProbabilisticGenotypes(genotype_names=donors)
    genotypes.add_vcf(args.vcf, prior_strength=args.genotype_prior_strength)
    print(f"{args.group}: {len(barcodes)} cells, {len(donors)} donors, {genotypes.n_variants} variants")

    snps = count_snps(
        bamfile_location=args.bam,
        chromosome2positions=genotypes.get_chromosome2positions(),
        barcode_handler=barcode_handler,
        joblib_n_jobs=args.threads,
        parse_read=functools.partial(parse_read, umi_tag=args.umi_tag),
    )

    snp_counts(snps, barcode_handler, barcodes).to_csv(f"{args.group}.snp_counts.tsv", sep="\t", index=False)

    refined, _ = Demultiplexer.learn_genotypes(
        snps, genotypes=genotypes, barcode_handler=barcode_handler, doublet_prior=args.doublet_prior
    )
    refined.save_betas(f"{args.group}.refined_genotypes.parquet")

    _, posteriors = Demultiplexer.predict_posteriors(
        snps, genotypes=refined, barcode_handler=barcode_handler, doublet_prior=args.doublet_prior
    )
    posteriors.to_csv(f"{args.group}.posteriors.tsv.gz", sep="\t")

    best = posteriors.idxmax(axis=1)
    prob = posteriors.max(axis=1)
    status = best.str.contains(r"\+").map({True: "doublet", False: "singlet"})
    status[prob < args.min_posterior] = "unassigned"
    donor = best.where(status == "singlet", status)

    out = pd.DataFrame({
        "cell_id": posteriors.index,
        "donor_group": args.group,
        "donor": donor.values,
        "status": status.values,
        "best_guess": best.values,
        "posterior": prob.values,
    })
    out.to_csv(f"{args.group}.assignments.tsv", sep="\t", index=False)
    print(out["donor"].value_counts().to_string())


if __name__ == "__main__":
    main()
