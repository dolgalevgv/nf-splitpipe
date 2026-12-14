#!/usr/bin/env python3
"""MultiQC custom content (*_mqc.json) for split-pipe and donor demultiplexing.

split-pipe (from the comb output; split-pipe saves the data behind its own report figures):
  general statistics   <sample>/report/sample_all_stats.csv
  barcode rank plot    <sample>/report/tscp_counts.csv
  saturation curves    <sample>/report/{tscp,gene}_counts_subsampled.csv (one curve per sublibrary)
  cells per well       bc1/bc2/bc3_well columns of the cell table
Donor demultiplexing (from the cell table and Demuxalot):
  cells per sample     donors (one hue per donor group), doublets, unassigned, other genomes, multiplets
  summary table        demultiplexing rates and SNP coverage per sample
  posteriors           distribution of the best posterior per sample
  doublet partners     per donor group: Demuxalot doublets per donor, split by the other donor
  vireo (if run)       cells per sample with the vireo calls; Demuxalot vs vireo per donor group
"""
import argparse
import colorsys
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

SPLITPIPE = {"parent_id": "splitpipe", "parent_name": "split-pipe",
             "parent_description": "Parse Biosciences split-pipe: figures of its own report, all sublibraries combined."}
DEMUX = {"parent_id": "demux", "parent_name": "Donor demultiplexing",
         "parent_description": "Genetic demultiplexing per donor group: Demuxalot (donor calls) and, if run, vireo (second caller)."}
FIXED_COLORS = {"Doublet": "#525252", "Unassigned": "#bdbdbd", "No donor call": "#e5e5e5", "Species multiplet": "#000000"}
OTHER_GENOME_COLORS = ["#b8a07e", "#8c7553", "#d9c9a8"]
EXTRA_COLORS = ["#ff7f00", "#ffb366", "#b35900"]


def write(name, content):
    with open(f"{name}_mqc.json", "w") as fh:
        json.dump(content, fh, indent=1)


def read_report(comb, sample, name):
    path = comb / sample / "report" / name
    return pd.read_csv(path, index_col=0) if path.exists() else None


def hex_color(h, s, l):
    return "#" + "".join(f"{round(c * 255):02x}" for c in colorsys.hls_to_rgb(h, l, s))


def sample_palette(n):
    return [hex_color((0.6 + i / max(n, 1)) % 1, 0.65, 0.45) for i in range(n)]


# ----------------------------------------------------------------------------- split-pipe

def general_stats(comb, samples, species):
    headers = {
        "number_of_cells": dict(title="Cells", description="Cells (all species)", format="{:,.0f}", scale="Blues"),
        "number_of_reads": dict(title="M Reads", description="Reads assigned to the sample (millions)",
                                modify=lambda x: x / 1e6, format="{:,.1f}", scale="Greens", hidden=True),
        "mean_reads_per_cell": dict(title="Reads/cell", description="Mean reads per cell", format="{:,.0f}", scale="Purples"),
        "sequencing_saturation": dict(title="Saturation", description="Sequencing saturation", suffix="%",
                                      modify=lambda x: x * 100, min=0, max=100, format="{:,.1f}", scale="RdYlGn"),
    }
    for sp in species:
        headers[f"{sp}_median_tscp_per_cell"] = dict(title=f"{sp} UMIs/cell", description=f"Median transcripts per {sp} cell",
                                                     format="{:,.0f}", scale="Oranges")
        headers[f"{sp}_median_genes_per_cell"] = dict(title=f"{sp} genes/cell", description=f"Median genes per {sp} cell",
                                                      format="{:,.0f}", scale="YlGn")
    data = {}
    for s in samples:
        df = read_report(comb, s, "sample_all_stats.csv")
        if df is None:
            continue
        col = "combined" if "combined" in df.columns else df.columns[0]
        values = pd.to_numeric(df[col], errors="coerce")
        data[s] = {k: (h.get("modify", lambda x: x))(float(values[k])) for k, h in headers.items()
                   if k in values.index and pd.notna(values[k])}
    for h in headers.values():
        h.pop("modify", None)
        h["namespace"] = "split-pipe"
    if data:
        write("splitpipe_general_stats", {"id": "splitpipe_general_stats", "plot_type": "generalstats",
                                          "headers": headers, "data": data})


def barcode_rank(comb, samples, n_points=400):
    data = {}
    for s in samples:
        df = read_report(comb, s, "tscp_counts.csv")
        if df is None or df.empty:
            continue
        counts = np.sort(df["count" if "count" in df.columns else df.columns[-1]].to_numpy())[::-1]
        ranks = np.unique(np.geomspace(1, len(counts), n_points).astype(int))
        data[s] = [[int(r), int(counts[r - 1])] for r in ranks]
    if data:
        write("splitpipe_barcode_rank", {
            **SPLITPIPE, "id": "splitpipe_barcode_rank", "section_name": "Barcode rank",
            "description": "Transcripts per barcode, barcodes ranked by transcripts (all sublibraries).",
            "plot_type": "linegraph",
            "pconfig": {"id": "splitpipe_barcode_rank_plot", "title": "split-pipe: barcode rank",
                        "xlab": "Barcode rank", "ylab": "Transcripts", "xlog": True, "ylog": True, "smooth_points": None},
            "data": data,
        })


def saturation(comb, samples, species):
    colors = dict(zip(samples, sample_palette(len(samples))))
    datasets, labels, series_colors = [], [], {}
    for sp in species:
        for fname, what in (("tscp_counts_subsampled.csv", "transcripts"), ("gene_counts_subsampled.csv", "genes")):
            ds = {}
            for s in samples:
                df = read_report(comb, s, fname)
                if df is None:
                    continue
                for col in df.columns:
                    # comb: '<species>__<sublibrary>'; a single sublibrary: '<species>'
                    sp_col, _, lib = col.partition("__")
                    if sp_col != sp:
                        continue
                    curve = pd.to_numeric(df[col], errors="coerce").dropna()
                    curve.index = pd.to_numeric(curve.index, errors="coerce")
                    name = f"{s} ({lib})" if lib else s
                    ds[name] = [[float(x), float(y)] for x, y in curve.sort_index().items() if pd.notna(x)]
                    series_colors[name] = colors[s]
            if ds:
                datasets.append(ds)
                labels.append({"name": f"{sp}: {what}", "ylab": f"Median {what} per {sp} cell", "xlab": "Reads per cell"})
    if datasets:
        write("splitpipe_saturation", {
            **SPLITPIPE, "id": "splitpipe_saturation", "section_name": "Saturation",
            "description": "Median transcripts / genes per cell when subsampling reads. One curve per sample and "
                           "sublibrary; curves of a sample share its colour.",
            "plot_type": "linegraph",
            "pconfig": {"id": "splitpipe_saturation_plot", "title": "split-pipe: saturation", "data_labels": labels,
                        "colors": series_colors, "xlab": "Reads per cell"},
            "data": datasets,
        })


def wells(cells):
    # wells like A1, or p2_B4 for kits with several plates
    pattern = re.compile(r"^(?:(?P<plate>[^_]+)_)?(?P<row>[A-Z])(?P<col>\d+)$")
    for rnd in (1, 2, 3):
        col = f"bc{rnd}_well"
        if col not in cells.columns:
            continue
        parts = cells[col].dropna().astype(str).str.extract(pattern).dropna(subset=["row"])
        if parts.empty:
            continue
        parts["plate_row"] = (parts["plate"].fillna("") + " " + parts["row"]).str.strip()
        parts["col"] = parts["col"].astype(int)
        counts = parts.groupby(["plate_row", "col"]).size()
        plates = sorted(parts["plate"].fillna("").unique())
        last_row = max("H", parts["row"].max())
        rows = [f"{p} {r}".strip() for p in plates for r in map(chr, range(ord("A"), ord(last_row) + 1))]
        cols = list(range(1, max(12, parts["col"].max()) + 1))
        matrix = [[int(counts.get((r, c), 0)) for c in cols] for r in rows]
        write(f"splitpipe_wells_round{rnd}", {
            **SPLITPIPE, "id": f"splitpipe_wells_round{rnd}", "section_name": f"Cells per well: round {rnd}",
            "description": f"Cells per round {rnd} barcoding well, all samples and sublibraries."
                           + (" Round 1 wells define the samples." if rnd == 1 else ""),
            "plot_type": "heatmap",
            # "Col N": numeric-looking labels would turn the axis numeric and shift the cells
            "xcats": [f"Col {c}" for c in cols], "ycats": rows,
            "pconfig": {"id": f"splitpipe_wells_round{rnd}_plot", "title": f"split-pipe: cells per well, round {rnd}",
                        "xlab": "Column", "ylab": "Row", "zlab": "Cells", "angled_xticks": False, "xcats_samples": False, "ycats_samples": False,
                        "cluster_rows": False, "cluster_cols": False, "square": True, "tt_decimals": 0,
                        "colstops": [[0, "#ffffff"], [1, "#943894"]], "display_values": True},
            "data": matrix,
        })


# ----------------------------------------------------------------------------- demultiplexing

def demux_sections(cells, groups, species, snp_counts, samples):
    demux_species = groups.loc[groups["mode"] == "demux", "species"].unique()
    if len(demux_species) == 0:
        return
    focal = demux_species[0]

    # Group of each sample, donors of each group (focal species), group colours
    group_order = list(dict.fromkeys(groups["donor_group"]))
    group_donors = {g: rows.iloc[0]["donors"].split(";")
                    for g, rows in groups[groups["species"] == focal].groupby("donor_group", sort=False)}
    sample_group = {s: row.donor_group for row in groups.itertuples() for s in row.samples.split(";")}
    samples = sorted(samples, key=lambda s: (group_order.index(sample_group[s]) if s in sample_group else len(group_order), samples.index(s)))

    has_vireo = "vireo_donor" in cells.columns
    status = cells["demux_status"].fillna("") if "demux_status" in cells.columns else pd.Series("", index=cells.index)
    demuxed = status.isin(["singlet", "doublet", "unassigned"])
    group = cells["donor_group"].fillna("").astype(str)
    vireo = cells["vireo_donor"].fillna("").astype(str) if has_vireo else None
    # donors vireo learned on top of the genotyped ones, per group
    group_extra = ({g: sorted(vireo[demuxed & (group == g)].loc[lambda x: x.str.fullmatch(r"extra\d+")].unique(),
                              key=lambda x: int(x[5:])) for g in group_order} if has_vireo else {})

    # Colours: one hue per donor group, lightness varied per donor; extra donors orange
    donor_color = {}
    for i, g in enumerate(group_order):
        donors = group_donors.get(g, [])
        hue = (0.58 + i / len(group_order)) % 1
        for j, d in enumerate(donors):
            light = 0.5 if len(donors) == 1 else 0.28 + 0.47 * j / (len(donors) - 1)
            donor_color[g, d] = hex_color(hue, 0.65, light)
        for k, x in enumerate(group_extra.get(g, [])):
            donor_color[g, x] = EXTRA_COLORS[k % len(EXTRA_COLORS)]
    others = [sp for sp in species if sp != focal]
    categories = {f"{g}: {d}": {"name": f"{g}: {d}", "color": c} for (g, d), c in donor_color.items()}
    for name in ("Doublet", "Unassigned", "No donor call"):
        categories[name] = {"name": name, "color": FIXED_COLORS[name]}
    for k, sp in enumerate(others):
        categories[f"{sp} (other genome)"] = {"name": f"{sp} (other genome)", "color": OTHER_GENOME_COLORS[k % len(OTHER_GENOME_COLORS)]}
    categories["Species multiplet"] = {"name": "Species multiplet", "color": FIXED_COLORS["Species multiplet"]}

    def cell_labels(calls):
        """Bar segment per cell: '<group>: <donor>' | Doublet | Unassigned | No donor call | other genome | multiplet"""
        label = pd.Series("No donor call", index=cells.index)
        single = ~calls.isin(["", "doublet", "unassigned"])
        label[single] = group[single] + ": " + calls[single]
        label[calls == "doublet"] = "Doublet"
        label[calls == "unassigned"] = "Unassigned"
        for sp in others:
            label[cells["species"] == sp] = f"{sp} (other genome)"
        label[~cells["species"].isin(species)] = "Species multiplet"
        return label

    def cells_bar(name, title, description, label):
        counts = pd.crosstab(cells["sample"], label)
        write(name, {
            **DEMUX, "id": name, "section_name": title, "description": description, "plot_type": "bargraph",
            "pconfig": {"id": f"{name}_plot", "title": f"Donor demultiplexing: {title.lower()}",
                        "ylab": "Cells", "sort_samples": False},
            "categories": {k: v for k, v in categories.items() if k in counts.columns},
            "data": {s: {c: int(counts.at[s, c]) for c in counts.columns if counts.at[s, c] > 0}
                     for s in samples if s in counts.index},
        })

    demuxalot_calls = cells["donor"].fillna("").astype(str).where(status != "", "")
    demuxalot_calls[status.isin(["doublet", "unassigned"])] = status
    cells_bar("demux_cells", "Cells per sample",
              f"{focal} cells by donor (one colour family per donor group; hover for donor names), "
              "doublets and unassigned cells, cells of other genomes and species multiplets. "
              "Samples are ordered by donor group.", cell_labels(demuxalot_calls))
    if has_vireo:
        # vireo replaces the Demuxalot calls; single-donor groups keep their direct assignment
        cells_bar("demux_vireo_cells", "Cells per sample: vireo",
                  f"As above, with the vireo calls for the {focal} cells sent to demultiplexing. Orange: donors vireo "
                  "learned from the data on top of the group's genotyped donors (extra1, ...). A large extra donor "
                  "means cells of a donor missing from the group's donor list (or with wrong genotypes).",
                  cell_labels(demuxalot_calls.where(~demuxed, vireo)))

    # Summary table: demultiplexed cells only
    dem = cells[status.isin(["singlet", "doublet", "unassigned"])].copy()
    if snp_counts is not None:
        dem = dem.join(snp_counts, how="left")
    table = {}
    for s in samples:
        sub = dem[dem["sample"] == s]
        if sub.empty:
            continue
        n = len(sub)
        row = {"group": sample_group.get(s, ""), "cells": n,
               "singlet": 100 * (sub["demux_status"] == "singlet").mean(),
               "doublet": 100 * (sub["demux_status"] == "doublet").mean(),
               "unassigned": 100 * (sub["demux_status"] == "unassigned").mean(),
               "posterior": float(sub["demux_posterior"].median())}
        if "snps" in sub.columns:
            row.update(snp_umis=float(sub["snp_umis"].median()), snps_median=float(sub["snps"].median()),
                       snps_mean=float(sub["snps"].mean()))
        if has_vireo:
            v = sub["vireo_donor"].fillna("").astype(str)
            both = (sub["demux_status"] == "singlet") & ~v.isin(["", "doublet", "unassigned"]) & ~v.str.fullmatch(r"extra\d+")
            row.update(vireo_singlet=100 * (~v.isin(["", "doublet", "unassigned"])).mean(),
                       vireo_doublet=100 * (v == "doublet").mean(),
                       vireo_extra=100 * v.str.fullmatch(r"extra\d+").mean())
            if both.any():
                row["agreement"] = 100 * (sub.loc[both, "donor"] == v[both]).mean()
        table[s] = row
    pct = dict(suffix="%", min=0, max=100, format="{:,.1f}")
    headers = {
        "group": dict(title="Donor group"),
        "cells": dict(title="Cells", description=f"{focal} cells demultiplexed", format="{:,.0f}", scale="Blues"),
        "singlet": dict(title="Singlets", scale="Greens", **pct),
        "doublet": dict(title="Doublets", scale="Reds", **pct),
        "unassigned": dict(title="Unassigned", description="Best posterior below the cutoff", scale="Oranges", **pct),
        "posterior": dict(title="Median posterior", min=0, max=1, format="{:,.3f}", scale="RdYlGn"),
        "snp_umis": dict(title="SNP UMIs/cell", description="Median UMIs covering at least one SNP", format="{:,.0f}", scale="Purples"),
        "snps_median": dict(title="SNPs/cell", description="Median distinct SNPs covered per cell", format="{:,.0f}", scale="Purples"),
        "snps_mean": dict(title="Mean SNPs/cell", description="Mean distinct SNPs covered per cell", format="{:,.1f}", scale="Purples"),
        "vireo_singlet": dict(title="vireo singlets", description="Cells vireo assigns to a donor (extra donors included)", scale="Greens", **pct),
        "vireo_doublet": dict(title="vireo doublets", scale="Reds", **pct),
        "vireo_extra": dict(title="Extra donors", description="Cells vireo assigns to donors it learned from the data "
                            "(not in the group's genotypes)", scale="Oranges", **pct),
        "agreement": dict(title="Agreement", description="Cells assigned to a genotyped donor by both callers: "
                          "% with the same donor", scale="RdYlGn", **pct),
    }
    if table:
        write("demux_summary", {
            **DEMUX, "id": "demux_summary", "section_name": "Summary",
            "description": "Per sample, cells sent to demultiplexing." + (" vireo columns: second caller." if has_vireo else ""),
            "plot_type": "table",
            "pconfig": {"id": "demux_summary_table", "title": "Donor demultiplexing: summary", "sort_rows": False},
            "headers": {k: v for k, v in headers.items() if any(k in r for r in table.values())},
            "data": table,
        })

    # Posterior distribution
    edges = np.linspace(0, 1, 51)
    centers = np.round((edges[:-1] + edges[1:]) / 2, 3)
    hist = {}
    for s in samples:
        post = dem.loc[dem["sample"] == s, "demux_posterior"].dropna().to_numpy()
        if len(post):
            h, _ = np.histogram(post, bins=edges)
            hist[s] = [[float(x), int(y)] for x, y in zip(centers, h)]
    if hist:
        write("demux_posteriors", {
            **DEMUX, "id": "demux_posteriors", "section_name": "Posterior probabilities",
            "description": "Best posterior (donor or donor pair) per cell. Cells below the cutoff are unassigned.",
            "plot_type": "linegraph",
            "pconfig": {"id": "demux_posteriors_plot", "title": "Donor demultiplexing: best posterior",
                        "xlab": "Posterior", "ylab": "Cells", "xmin": 0, "xmax": 1, "logswitch": True},
            "data": hist,
        })

    # Per donor group (one button per group): doublet partners, Demuxalot vs vireo
    groups_dem = [g for g in group_order if (demuxed & (group == g)).any()]
    plain = ("doublet", "unassigned", "no call")
    cats_of = lambda g, names: {n: {"name": n.capitalize() if n in plain else n,
                                    "color": donor_color.get((g, n), FIXED_COLORS.get(n.capitalize(), "#e5e5e5"))}
                                for n in names}
    pairs_data, pairs_cats = [], []
    best = cells["demux_best_guess"].fillna("").astype(str) if "demux_best_guess" in cells.columns else None
    for g in groups_dem if best is not None else []:
        donors = group_donors.get(g, [])
        pairs = best[(status == "doublet") & (group == g)].str.split("+", regex=False)
        counts = {d: {} for d in donors}
        for pair in pairs:
            if len(pair) == 2:
                for a_, b_ in (pair, pair[::-1]):
                    counts.setdefault(a_, {})
                    counts[a_][b_] = counts[a_].get(b_, 0) + 1
        pairs_data.append(counts)
        pairs_cats.append(cats_of(g, donors))
    if any(any(v for v in d.values()) for d in pairs_data):
        write("demux_doublet_pairs", {
            **DEMUX, "id": "demux_doublet_pairs", "section_name": "Doublet partners",
            "description": "Demuxalot doublets per donor, split by the other donor of the pair (one button per donor "
                           "group; each doublet counts for both donors). Doublets should spread roughly in proportion "
                           "to donor sizes; one donor dominating usually means a problem with that donor (genotype "
                           "quality, sample swap) or a donor missing from the group's donor list.",
            "plot_type": "bargraph",
            "pconfig": {"id": "demux_doublet_pairs_plot", "title": "Donor demultiplexing: doublet partners",
                        "ylab": "Doublets", "sort_samples": False,
                        "data_labels": [{"name": g, "ylab": "Doublets"} for g in groups_dem]},
            "categories": pairs_cats,
            "data": pairs_data,
        })

    if has_vireo:
        agree_data, agree_cats = [], []
        for g in groups_dem:
            sub = demuxed & (group == g)
            rows = demuxalot_calls[sub]
            cols = vireo[sub].replace("", "no call")
            order = group_donors.get(g, []) + ["doublet", "unassigned"]
            tab = pd.crosstab(rows, cols)
            agree_data.append({r.capitalize() if r in ("doublet", "unassigned") else r:
                               {c: int(tab.at[r, c]) for c in tab.columns if tab.at[r, c] > 0}
                               for r in order if r in tab.index})
            agree_cats.append(cats_of(g, group_donors.get(g, []) + group_extra.get(g, []) + ["doublet", "unassigned", "no call"]))
        write("demux_vireo_agreement", {
            **DEMUX, "id": "demux_vireo_agreement", "section_name": "Demuxalot vs vireo",
            "description": "One bar per Demuxalot call, split by the vireo call of the same cells (one button per "
                           "donor group). Agreement: each donor bar in its own colour. Orange segments: cells vireo "
                           "gives to an extra donor learned from the data.",
            "plot_type": "bargraph",
            "pconfig": {"id": "demux_vireo_agreement_plot", "title": "Donor demultiplexing: Demuxalot vs vireo",
                        "ylab": "Cells", "sort_samples": False,
                        "data_labels": [{"name": g, "ylab": "Cells"} for g in groups_dem]},
            "categories": agree_cats,
            "data": agree_data,
        })


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--comb", required=True, help="split-pipe comb output dir")
    ap.add_argument("--cells", required=True, help="cell_metadata.tsv.gz from make_anndata.py")
    ap.add_argument("--groups", required=True, help="donor groups table")
    ap.add_argument("--snp-counts", nargs="*", default=[], help="Demuxalot <group>.snp_counts.tsv")
    ap.add_argument("--species", nargs="+", required=True, help="genome species names")
    args = ap.parse_args()

    comb = Path(args.comb)
    cells = pd.read_csv(args.cells, sep="\t", index_col="cell_id", low_memory=False)
    cells["sample"] = cells["sample"].astype(str)
    cells["species"] = cells["species"].astype(str)
    groups = pd.read_csv(args.groups, sep="\t", dtype=str, keep_default_na=False)
    snp_counts = (pd.concat(pd.read_csv(f, sep="\t", index_col="cell_id") for f in args.snp_counts)
                  if args.snp_counts else None)

    # Samples with split-pipe report data, in comb order; then any others with cells
    samples = sorted(p.parent.parent.name for p in comb.glob("*/report/sample_all_stats.csv"))
    samples += [s for s in cells["sample"].unique() if s not in samples]

    general_stats(comb, samples, args.species)
    barcode_rank(comb, samples)
    saturation(comb, samples, args.species)
    wells(cells)
    demux_sections(cells, groups, args.species, snp_counts, samples)


if __name__ == "__main__":
    main()
