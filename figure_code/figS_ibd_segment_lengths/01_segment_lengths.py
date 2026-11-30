#!/usr/bin/env python3
"""Supplementary figure: lengths of individual IBD segments within each
admixed population (Referee 1: IBD segment-length distribution).

Uses the same segments as Figure 3 / S5: pileup-masked hap-ibd segments,
KING unrelated individuals, both individuals from the same population, and
not the two haplotypes of one individual. Unlike S5, which adds up all
segments per pair of haplotypes, every segment is counted on its own.

Usage:
    python figure_code/figS_ibd_segment_lengths/01_segment_lengths.py
    sbatch -J ibd_lengths run.script figure_code/figS_ibd_segment_lengths/01_segment_lengths.py

Output:
    $FIGURE_DIR/ibd_segment_lengths.png
    $TABLE_DIR/ibd_segment_lengths_summary.csv   n, median, mean, 90th percentile, max (cM)
"""

import argparse
import importlib.util
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

_root = next(p for p in Path(__file__).resolve().parents if (p / "config.py").exists())
sys.path.insert(0, str(_root))
from config import FIGURE_DIR, TABLE_DIR  # noqa: E402

# reuse the Figure 3 readers so the segment set is identical
_spec = importlib.util.spec_from_file_location(
    "within_pop", _root / "figure_code" / "fig3" / "01_within_population_ibd.py")
within_pop = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(within_pop)

POPS = ["CLM", "MXL", "PEL", "PUR"]
COLORS = {"CLM": "#A3D9FF", "MXL": "#DA3E52", "PEL": "#96E6B3", "PUR": "#7E6B8F"}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pops", nargs="+", default=POPS)
    args = p.parse_args()

    pop_of = within_pop.load_population_map()
    related = within_pop.load_related_samples()
    seg = within_pop.read_ibd_segments()

    seg["pop1"] = seg["id1"].map(pop_of)
    seg["pop2"] = seg["id2"].map(pop_of)
    keep = ((seg["pop1"] == seg["pop2"]) & seg["pop1"].isin(args.pops)
            & (seg["id1"] != seg["id2"])
            & ~seg["id1"].isin(related) & ~seg["id2"].isin(related))
    seg = seg.loc[keep, ["pop1", "cM"]].rename(columns={"pop1": "pop"})

    rows = []
    for pop in args.pops:
        v = seg.loc[seg["pop"] == pop, "cM"].to_numpy()
        rows.append({"pop": pop, "segments": len(v),
                     "median_cM": np.median(v) if len(v) else np.nan,
                     "mean_cM": v.mean() if len(v) else np.nan,
                     "p90_cM": np.percentile(v, 90) if len(v) else np.nan,
                     "max_cM": v.max() if len(v) else np.nan,
                     "pct_over_10cM": 100 * (v > 10).mean() if len(v) else np.nan})
    table = pd.DataFrame(rows)
    print(table.round(2).to_string(index=False))
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLE_DIR / "ibd_segment_lengths_summary.csv", index=False)

    # one histogram per population, same log-spaced bins; each population's
    # bars add up to 1 (proportion of that population's segments)
    hi = max(seg["cM"].max(), 2.5)
    bins = np.logspace(np.log10(2), np.log10(hi), 40)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), sharex=True, sharey=True)
    for ax, pop in zip(axes.flat, args.pops):
        v = seg.loc[seg["pop"] == pop, "cM"].to_numpy()
        if len(v):
            ax.hist(v, bins=bins, weights=np.full(len(v), 1 / len(v)),
                    color=COLORS.get(pop, "grey"), edgecolor="black", linewidth=0.4)
        ax.set_xscale("log")
        # plain-number ticks (2, 5, 10, 20, ...) instead of 2 x 10^0
        ax.xaxis.set_major_locator(FixedLocator([t for t in (2, 3, 5, 10, 20, 50, 100, 200) if t <= hi * 1.05]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_title(f"{pop} (n = {len(v):,} segments)", fontsize=15)
        ax.tick_params(labelsize=12)
    for ax in axes.flat[len(args.pops):]:
        ax.axis("off")
    fig.supxlabel("IBD segment length (cM)", fontsize=16)
    fig.supylabel("Proportion of segments", fontsize=16)
    fig.tight_layout()
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    out = FIGURE_DIR / "ibd_segment_lengths.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print(f"wrote {out}\nwrote {TABLE_DIR / 'ibd_segment_lengths_summary.csv'}")


if __name__ == "__main__":
    main()
