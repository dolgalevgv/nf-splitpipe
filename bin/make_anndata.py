#!/usr/bin/env python3
"""Build AnnData objects from split-pipe comb output (raw counts; no filtering or normalisation).

  <species>.h5ad    cells of that species x genes of that species, one file per genome.
                    obs: split-pipe metadata, library, sample covariates, donor_group, donor,
                    donor metadata, Demuxalot results (demux_*) and vireo results (vireo_*, if run).
                    Species multiplets are left out.
  cell_metadata.tsv.gz   obs of all cells, species multiplets included (input of the QC report)
  donor_counts.tsv       cells per (sample, species) x donor

donor values: donor name | doublet | unassigned (Demuxalot) | empty (no donors for that sample/species)
vireo_donor:  donor name | extra<N> (donor learned from the data, not in the group's genotypes) | doublet | unassigned
"""
import argparse
from pathlib import Path

import anndata as ad
import pandas as pd
import scipy.io
import scipy.sparse as sp


def read_sample(dge_dir: Path) -> ad.AnnData:
    """split-pipe DGE folder: count_matrix.mtx is cells x genes."""
    X = sp.csr_matrix(scipy.io.mmread(dge_dir / "count_matrix.mtx"))
    obs = pd.read_csv(dge_dir / "cell_metadata.csv", index_col=0)
    var = pd.read_csv(dge_dir / "all_genes.csv", index_col=0)
    obs.index = obs.index.astype(str)
    var.index = var.index.astype(str)
    return ad.AnnData(X=X, obs=obs, var=var)


def add_columns(obs: pd.DataFrame, table: pd.DataFrame, key: str, what: str) -> None:
    """Add the columns of `table` (indexed by values of obs[key]) to obs; refuse to overwrite."""
    clash = set(table.columns) & set(obs.columns)
    if clash:
        raise SystemExit(f"{what} column(s) {sorted(clash)} clash with existing cell metadata")
    for col in table.columns:
        obs[col] = obs[key].map(table[col])


def add_vireo(obs: pd.DataFrame, files: list, vcf_to_donor: dict) -> None:
    """vireo calls -> vireo_* columns; donors vireo learned on top of the genotyped ones -> extra1, extra2, ..."""
    calls = []
    for f in files:
        df = pd.read_csv(f, sep="\t", dtype={"donor_id": str, "best_singlet": str, "best_doublet": str})
        # vireo names the extra donors donor<k>, k counting on from the genotyped donors
        labels = pd.concat([df["best_singlet"], df["best_doublet"].str.split(",").explode()]).dropna().unique()
        extra = sorted((x for x in labels if x not in vcf_to_donor), key=lambda x: int(x[5:]) if x[5:].isdigit() else 0)
        names = {**vcf_to_donor, **{x: f"extra{i + 1}" for i, x in enumerate(extra)}}
        df["donor_id"] = df["donor_id"].map(lambda x: names.get(x, x))
        df["best_singlet"] = df["best_singlet"].map(names)
        df["best_doublet"] = df["best_doublet"].map(lambda x: "+".join(names[p] for p in x.split(",")) if isinstance(x, str) else "")
        calls.append(df.set_index("cell"))
    calls = pd.concat(calls)
    obs["vireo_donor"] = calls["donor_id"].reindex(obs.index).fillna("")
    obs["vireo_best_singlet"] = calls["best_singlet"].reindex(obs.index).fillna("")
    obs["vireo_best_doublet"] = calls["best_doublet"].reindex(obs.index).fillna("")
    obs["vireo_prob_max"] = calls["prob_max"].reindex(obs.index)
    obs["vireo_prob_doublet"] = calls["prob_max_doublet"].reindex(obs.index)
    obs["vireo_n_vars"] = calls["n_vars"].reindex(obs.index)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--comb", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--donors", help="--donors sheet (optional)")
    ap.add_argument("--groups", required=True)
    ap.add_argument("--cells", required=True)
    ap.add_argument("--assignments", nargs="*", default=[])
    ap.add_argument("--vireo", nargs="*", default=[], help="vireo <group>.vireo_donor_ids.tsv")
    ap.add_argument("--species", required=True, nargs="+", help="genome species names")
    args = ap.parse_args()

    samples = pd.read_csv(args.samples, dtype=str, keep_default_na=False).set_index("sample")
    groups = pd.read_csv(args.groups, sep="\t", dtype=str, keep_default_na=False)
    cells = pd.read_csv(args.cells, sep="\t", dtype=str, keep_default_na=False).set_index("cell_id")
    donors = (
        pd.read_csv(args.donors, dtype=str, keep_default_na=False).set_index("donor")
        if args.donors else pd.DataFrame(columns=["species", "vcf_id"], index=pd.Index([], name="donor"))
    )
    donors["vcf_id"] = donors["vcf_id"].where(donors["vcf_id"] != "", donors.index.to_series())
    vcf_to_donor = dict(zip(donors["vcf_id"], donors.index))

    adata = ad.concat({s: read_sample(Path(args.comb) / s / "DGE_filtered") for s in samples.index}, join="outer", merge="first")
    obs = adata.obs
    print(f"{adata.n_obs} cells; species: {obs['species'].value_counts().to_dict()}")
    obs["library"] = cells["library"].reindex(obs.index).values
    obs["library_index"] = cells["library_index"].reindex(obs.index).astype(int).values
    obs["donor_group"] = cells["donor_group"].reindex(obs.index).values
    add_columns(obs, samples.drop(columns=[c for c in ("wells", "donors") if c in samples.columns]), "sample", "Sample")

    # Donors: single-donor (group, species) -> direct assignment; several -> Demuxalot
    obs["donor"] = ""
    obs["demux_status"] = ""
    for row in groups[groups["mode"] == "single"].itertuples():
        mask = (obs["donor_group"] == row.donor_group) & (obs["species"] == row.species)
        obs.loc[mask, "donor"] = row.donors
        obs.loc[mask, "demux_status"] = "single_donor"
    if args.assignments:
        calls = pd.concat([pd.read_csv(f, sep="\t", dtype={"posterior": float}) for f in args.assignments]).set_index("cell_id")
        to_name = lambda label: "+".join(vcf_to_donor.get(x, x) for x in label.split("+"))
        calls["donor"] = calls["donor"].map(to_name)
        calls["best_guess"] = calls["best_guess"].map(to_name)
        idx = calls.index.intersection(obs.index)
        obs.loc[idx, "donor"] = calls.loc[idx, "donor"]
        obs.loc[idx, "demux_status"] = calls.loc[idx, "status"]
        obs["demux_best_guess"] = calls["best_guess"].reindex(obs.index).fillna("")
        obs["demux_posterior"] = calls["posterior"].reindex(obs.index)
    if args.vireo:
        add_vireo(obs, args.vireo, vcf_to_donor)
    add_columns(obs, donors.drop(columns=["species", "vcf_id"]), "donor", "Donor")
    adata.obs = obs

    for species in args.species:
        sub = adata[obs["species"] == species, adata.var["genome"] == species].copy()
        sub.write_h5ad(f"{species}.h5ad", compression="gzip")
        print(f"{species}: {sub.n_obs} cells x {sub.n_vars} genes")
    print(f"species multiplets left out: {int((~obs['species'].isin(args.species)).sum())}")

    obs.to_csv("cell_metadata.tsv.gz", sep="\t", index_label="cell_id")
    counts = pd.crosstab([obs["sample"], obs["species"]], obs["donor"].replace("", "none"))
    counts.to_csv("donor_counts.tsv", sep="\t")


if __name__ == "__main__":
    main()
