#!/usr/bin/env python3
"""Mean IBD per pair, standard vs single-donor simulations (supplementary
figure placed just before the donor-vs-standard slope figure).

For each admixed population, one box per model of the mean IBD per pair
across ALL pairs (zero pairs included), one value per replicate. Dashed line:
mean for simulated IBS (same history in both models; the donor runs reuse the
standard IBS samples). Under the standard model the admixed populations fall
below IBS; a single 10% European donor lifts the more European populations
above it.

Redraws from files already written by 03_plot_sim_ibd_per_pair.py (standard)
and 05_sim_ibd_per_pair_donor.py (donor); nothing is recomputed, so this runs
in seconds on the login node. --with-nonzero-panel adds an S7-style first
panel (pairs with any IBD, standard and donor side by side).

Usage:
    python figure_code/fig6/06_plot_standard_vs_donor_boxplots.py

Output:
    $FIGURE_DIR/IBD_simmed_mean_standard_vs_donor.png
    $TABLE_DIR/IBD_simmed_mean_standard_vs_donor.csv   means over replicates and ratio to IBS
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

_root = next(p for p in Path(__file__).resolve().parents if (p / "config.py").exists())
sys.path.insert(0, str(_root))
from config import FIGURE_DIR, TABLE_DIR  # noqa: E402

ADMIXED = ["CLM", "MXL", "PEL", "PUR"]
IBS_COLOR = "#1f4e79"
MODEL_COLORS = {"Standard": "#DCC48E", "Single donor": "#7E6B8F"}   # as in the slope figure
FILES = {"Standard": "IBD_boxplots_sims_standard", "Single donor": "IBD_boxplots_sims_donor"}
W = 0.36


def load(need_pairs):
    pairs, reps = {}, {}
    for model, stem in FILES.items():
        csv = TABLE_DIR / f"{stem}_replicates.csv"
        npz = TABLE_DIR / f"{stem}_pairs.npz"
        for f in ([csv, npz] if need_pairs else [csv]):
            if not f.exists():
                sys.exit(f"Missing {f}\nRun 03_plot_sim_ibd_per_pair.py and 05_sim_ibd_per_pair_donor.py first.")
        reps[model] = pd.read_csv(csv)
        if need_pairs:
            pairs[model] = np.load(npz)
    return pairs, reps


def boxes(ax, data, pos, cols):
    b = ax.boxplot(data, positions=pos, widths=W * 0.9, patch_artist=True, showfliers=False)
    for patch, c in zip(b["boxes"], cols):
        patch.set_facecolor(c)


def draw_nonzero(ax, pairs):
    ibs = pairs["Standard"]["IBS"]
    data, pos, cols = [ibs[ibs > 0]], [0], [IBS_COLOR]
    for k, pop in enumerate(ADMIXED, start=1):
        for j, model in enumerate(MODEL_COLORS):
            v = pairs[model][pop]
            data.append(v[v > 0]); pos.append(k + (j - 0.5) * W); cols.append(MODEL_COLORS[model])
    boxes(ax, data, pos, cols)
    ax.set_xticks(range(len(ADMIXED) + 1))
    ax.set_xticklabels(["IBS"] + ADMIXED, fontsize=15)
    ax.set_ylabel("Total IBD (cM) per pair, pairs with IBD", fontsize=15)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--with-nonzero-panel", action="store_true")
    args = ap.parse_args()
    pairs, reps = load(args.with_nonzero_panel)

    ibs_mean = reps["Standard"].query("sample == 'IBS'")["mean_all"].mean()
    rows, data, pos, cols = [], [], [], []
    for k, pop in enumerate(ADMIXED, start=1):
        for j, model in enumerate(MODEL_COLORS):
            r = reps[model]
            v = r[(r["simulation"] == pop) & (r["sample"] == pop)]["mean_all"].dropna().to_numpy()
            data.append(v); pos.append(k + (j - 0.5) * W); cols.append(MODEL_COLORS[model])
            rows.append({"pop": pop, "model": model, "n_replicates": len(v),
                         "mean_IBD_all_pairs": v.mean(), "IBS_mean": ibs_mean,
                         "ratio_to_IBS": v.mean() / ibs_mean})
    table = pd.DataFrame(rows)
    print(table.round(4).to_string(index=False))
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLE_DIR / "IBD_simmed_mean_standard_vs_donor.csv", index=False)

    if args.with_nonzero_panel:
        fig, (ax_a, ax) = plt.subplots(1, 2, figsize=(15, 6))
        draw_nonzero(ax_a, pairs)
    else:
        fig, ax = plt.subplots(figsize=(8, 6))
        ax_a = None
    boxes(ax, data, pos, cols)
    ax.axhline(ibs_mean, color=IBS_COLOR, linestyle="--", linewidth=1.5)
    ax.text(4.88, ibs_mean, "IBS", color=IBS_COLOR, ha="right", va="bottom", fontsize=13)
    ax.set_xticks(range(1, len(ADMIXED) + 1))
    ax.set_xticklabels(ADMIXED, fontsize=15)
    ax.set_xlim(0.4, 4.9)
    ax.set_ylabel("Mean IBD (cM) per pair, all pairs", fontsize=15)
    ax.legend(handles=[Patch(facecolor=c, edgecolor="black", label=m) for m, c in MODEL_COLORS.items()],
              fontsize=12, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False)
    for a in (ax_a, ax):
        if a is not None:
            a.tick_params(axis="y", labelsize=12)
    if ax_a is not None:
        for a, letter in ((ax_a, "A"), (ax, "B")):
            a.text(-0.1, 1.03, letter, transform=a.transAxes, fontsize=20, fontweight="bold")

    fig.tight_layout()
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    out = FIGURE_DIR / "IBD_simmed_mean_standard_vs_donor.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print(f"wrote {out}\nwrote {TABLE_DIR / 'IBD_simmed_mean_standard_vs_donor.csv'}")


if __name__ == "__main__":
    main()
