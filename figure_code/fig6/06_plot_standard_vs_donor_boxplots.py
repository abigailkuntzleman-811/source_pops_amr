#!/usr/bin/env python3
"""Figure S7 with the standard and single-donor simulations side by side.

Redraws from files already written by 03_plot_sim_ibd_per_pair.py (standard)
and 05_sim_ibd_per_pair_donor.py (single 10% European donor); nothing is
recomputed, so this runs in seconds on the login node.

Panel A: IBD per pair for pairs with any IBD (as in S7), standard and donor
         boxes side by side for each admixed population; IBS once (it has the
         same history in both models, and the donor runs reuse the standard
         IBS samples).
Panel B: mean IBD per pair across ALL pairs (zero pairs included), one value
         per replicate. This is the quantity that differs between the models:
         under the standard model admixed populations fall below IBS, and the
         donor model lifts the more European populations above it. Dashed
         line: mean for IBS.

Usage:
    python figure_code/fig6/06_plot_standard_vs_donor_boxplots.py

Output: $FIGURE_DIR/IBD_simmed_boxplots_standard_vs_donor.png
"""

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
MODEL_COLORS = {"Standard": "#DCC48E", "Single donor": "#7E6B8F"}   # as in S11
FILES = {"Standard": "IBD_boxplots_sims_standard", "Single donor": "IBD_boxplots_sims_donor"}


def load():
    pairs, reps = {}, {}
    for model, stem in FILES.items():
        npz, csv = TABLE_DIR / f"{stem}_pairs.npz", TABLE_DIR / f"{stem}_replicates.csv"
        for f in (npz, csv):
            if not f.exists():
                sys.exit(f"Missing {f}\nRun 03_plot_sim_ibd_per_pair.py and 05_sim_ibd_per_pair_donor.py first.")
        pairs[model] = np.load(npz)
        reps[model] = pd.read_csv(csv)
    return pairs, reps


def main():
    pairs, reps = load()
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(15, 6))
    w = 0.36

    # ---- A: pairs with any IBD ----
    data, pos, cols = [], [], []
    ibs = pairs["Standard"]["IBS"]
    data.append(ibs[ibs > 0]); pos.append(0); cols.append(IBS_COLOR)
    for k, pop in enumerate(ADMIXED, start=1):
        for j, model in enumerate(MODEL_COLORS):
            v = pairs[model][pop]
            data.append(v[v > 0]); pos.append(k + (j - 0.5) * w); cols.append(MODEL_COLORS[model])
    box = ax_a.boxplot(data, positions=pos, widths=w * 0.9, patch_artist=True, showfliers=False)
    for patch, c in zip(box["boxes"], cols):
        patch.set_facecolor(c)
    ax_a.set_ylabel("Total IBD (cM) per pair, pairs with IBD", fontsize=15)

    # ---- B: per-replicate mean over all pairs ----
    ibs_mean = reps["Standard"].query("sample == 'IBS'")["mean_all"].mean()
    data, pos, cols = [], [], []
    for k, pop in enumerate(ADMIXED, start=1):
        for j, model in enumerate(MODEL_COLORS):
            r = reps[model]
            v = r[(r["simulation"] == pop) & (r["sample"] == pop)]["mean_all"].dropna().to_numpy()
            data.append(v); pos.append(k + (j - 0.5) * w); cols.append(MODEL_COLORS[model])
    box = ax_b.boxplot(data, positions=pos, widths=w * 0.9, patch_artist=True, showfliers=False)
    for patch, c in zip(box["boxes"], cols):
        patch.set_facecolor(c)
    ax_b.axhline(ibs_mean, color=IBS_COLOR, linestyle="--", linewidth=1.5)
    ax_b.text(4.55, ibs_mean, " IBS", color=IBS_COLOR, va="center", fontsize=13)
    ax_b.set_ylabel("Mean IBD (cM) per pair, all pairs", fontsize=15)

    ax_a.set_xticks(range(len(ADMIXED) + 1))
    ax_a.set_xticklabels(["IBS"] + ADMIXED, fontsize=15)
    ax_b.set_xticks(range(1, len(ADMIXED) + 1))
    ax_b.set_xticklabels(ADMIXED, fontsize=15)
    ax_b.set_xlim(0.4, 4.9)
    for ax, letter in ((ax_a, "A"), (ax_b, "B")):
        ax.tick_params(axis="y", labelsize=12)
        ax.text(-0.1, 1.03, letter, transform=ax.transAxes, fontsize=20, fontweight="bold")
    ax_b.legend(handles=[Patch(facecolor=c, edgecolor="black", label=m) for m, c in MODEL_COLORS.items()],
                fontsize=12, loc="upper left")

    fig.tight_layout()
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    out = FIGURE_DIR / "IBD_simmed_boxplots_standard_vs_donor.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
