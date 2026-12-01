#!/usr/bin/env python3
"""Build AnnData objects from split-pipe comb output (raw counts; no filtering or normalisation).

  <species>.h5ad    cells of that species x genes of that species, one file per genome.
                    obs: split-pipe metadata, library, sample covariates, donor_group, donor,
                    donor metadata and Demuxalot results (demux_*). Species multiplets are left out.
  donor_counts.tsv / donor_counts_mqc.tsv    cells per (sample, species) x donor

donor values: donor name | doublet | unassigned (Demuxalot) | empty (no donors for that sample/species)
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


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--comb", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--donors", help="--donors sheet (optional)")
    ap.add_argument("--groups", required=True)
    ap.add_argument("--cells", required=True)
    ap.add_argument("--assignments", nargs="*", default=[])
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
    add_columns(obs, donors.drop(columns=["species", "vcf_id"]), "donor", "Donor")
    adata.obs = obs

    for species in args.species:
        sub = adata[obs["species"] == species, adata.var["genome"] == species].copy()
        sub.write_h5ad(f"{species}.h5ad", compression="gzip")
        print(f"{species}: {sub.n_obs} cells x {sub.n_vars} genes")
    print(f"species multiplets left out: {int((~obs['species'].isin(args.species)).sum())}")

    counts = pd.crosstab([obs["sample"], obs["species"]], obs["donor"].replace("", "none"))
    counts.to_csv("donor_counts.tsv", sep="\t")
    flat = counts.copy()
    flat.index = [f"{s} ({sp})" for s, sp in flat.index]
    with open("donor_counts_mqc.tsv", "w") as fh:
        fh.write("# id: 'donor_counts'\n# section_name: 'Cells per donor'\n# plot_type: 'table'\n")
        flat.to_csv(fh, sep="\t", index_label="sample")


if __name__ == "__main__":
    main()
