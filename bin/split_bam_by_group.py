#!/usr/bin/env python3
"""Split one split-pipe library BAM into per-donor-group BAMs for genetic demultiplexing.

Keeps only reads that
  - belong to a cell marked demux=true in the cell table (CB tag + __s<N> library suffix),
  - are primary and uniquely mapped (MAPQ 255, STAR) to a contig of the demultiplexed species.
The CB tag is rewritten to the comb cell ID (<CB>__s<N>) so barcodes stay unique after
merging libraries. Output: <outdir>/<donor_group>.bam (unsorted).
"""
import argparse
import csv
from pathlib import Path

import pysam


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--cells", required=True, help="TSV from make_cell_table.py")
    ap.add_argument("--library-index", required=True, type=int, help="N in the __s<N> cell ID suffix")
    ap.add_argument("--contig-prefix", default="", help="contig prefix of the species, e.g. human_")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", type=int, default=1)
    args = ap.parse_args()

    suffix = f"__s{args.library_index}"
    # split-pipe CB (well indexes) -> (comb cell ID, donor group)
    with open(args.cells, newline="") as fh:
        lookup = {
            row["cell_id"][: -len(suffix)]: (row["cell_id"], row["donor_group"])
            for row in csv.DictReader(fh, delimiter="\t")
            if row["demux"] == "True" and row["library_index"] == str(args.library_index)
        }
    print(f"library {args.library_index}: {len(lookup)} cells to demultiplex")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    bam = pysam.AlignmentFile(args.bam, "rb", threads=args.threads)
    keep_tids = {i for i, name in enumerate(bam.references) if name.startswith(args.contig_prefix)}

    outputs = {}
    n_total = n_kept = 0
    for read in bam.fetch(until_eof=True):
        n_total += 1
        if (
            read.is_unmapped
            or read.is_secondary
            or read.is_supplementary
            or read.mapping_quality != 255
            or read.reference_id not in keep_tids
            or not read.has_tag("CB")
        ):
            continue
        hit = lookup.get(read.get_tag("CB"))
        if hit is None:
            continue
        cell_id, group = hit
        if group not in outputs:
            outputs[group] = pysam.AlignmentFile(str(outdir / f"{group}.bam"), "wb", template=bam)
        read.set_tag("CB", cell_id)
        outputs[group].write(read)
        n_kept += 1

    for handle in outputs.values():
        handle.close()
    print(f"reads: {n_total} total, {n_kept} kept, donor groups: {sorted(outputs)}")
    if lookup and n_kept == 0:
        raise SystemExit("No reads matched the cell table: check CB format vs. comb cell IDs")


if __name__ == "__main__":
    main()
