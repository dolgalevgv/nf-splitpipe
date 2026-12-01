#!/usr/bin/env python3
"""Cell table from split-pipe comb output, with library and donor group.

Output columns: cell_id, sample, species, library_index, library, donor_group, demux
  cell_id       split-pipe comb barcode, e.g. 12_34_56__s3
  library_index N from the __s<N> suffix (position in `split-pipe --mode comb --sublibraries`)
  demux         True if the cell's (donor_group, species) has several donors -> genetic demultiplexing
"""
import argparse
from pathlib import Path

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--comb", required=True, help="split-pipe comb output dir")
    ap.add_argument("--samples", required=True, help="--samples sheet")
    ap.add_argument("--groups", required=True, help="donor groups: donor_group,species,mode,donors,vcf_ids,samples")
    ap.add_argument("--libraries", required=True, help="library_index,library")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    samples = pd.read_csv(args.samples, dtype=str, keep_default_na=False)
    groups = pd.read_csv(args.groups, sep="\t", dtype=str, keep_default_na=False)
    libraries = pd.read_csv(args.libraries, sep="\t", dtype=str).set_index("library_index")["library"]

    sample_group = {s: g for g, ss in zip(groups["donor_group"], groups["samples"]) for s in ss.split(";")}
    demux = set(zip(groups.loc[groups["mode"] == "demux", "donor_group"], groups.loc[groups["mode"] == "demux", "species"]))

    tables = []
    for sample in samples["sample"]:
        meta = pd.read_csv(Path(args.comb) / sample / "DGE_filtered" / "cell_metadata.csv", index_col=0)
        print(f"{sample}: {len(meta)} cells, species: {meta['species'].value_counts().to_dict()}")
        tables.append(pd.DataFrame({"cell_id": meta.index.astype(str), "sample": sample, "species": meta["species"].values}))

    cells = pd.concat(tables, ignore_index=True)
    if cells["cell_id"].duplicated().any():
        raise SystemExit("Duplicated cell IDs across samples: check for overlapping wells in --samples")
    cells["library_index"] = cells["cell_id"].str.extract(r"__s(\d+)$", expand=False)
    cells["library"] = cells["library_index"].map(libraries)
    cells["donor_group"] = cells["sample"].map(sample_group).fillna("")
    cells["demux"] = [(g, s) in demux for g, s in zip(cells["donor_group"], cells["species"])]
    cells.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {len(cells)} cells, {int(cells['demux'].sum())} to demultiplex")


if __name__ == "__main__":
    main()
