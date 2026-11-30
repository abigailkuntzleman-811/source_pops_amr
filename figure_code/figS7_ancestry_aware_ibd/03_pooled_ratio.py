#!/usr/bin/env python3
"""Pooled ancestry-aware IBD (a summary version of the S10 figure).

For each population and ancestry a, pooled over all haplotype pairs
(pairs with zero IBD included):

    pooled_a = sum over pairs of |IBD  ∩ A_a,i ∩ A_a,j|  /  sum over pairs of |A_a,i ∩ A_a,j|

i.e. the fraction of all shared ancestry-a sequence (in bp) that is covered by
IBD. Pooling weights every bp equally, so pairs sharing only a little of one
ancestry (often African) cannot produce large, unstable ratios.

Plotted for each population (log scale). Compare populations for a given
ancestry only. Do not compare ancestries within a population: IBD segments are
inherited from one ancestor and so always land on matching ancestry
(probability ~ p_a), while background sharing of ancestry a scales with p_a^2,
so the ratio is inflated roughly as 1/p_a for an ancestry that is rare in the
population. The CSV still has the within-population "relative" columns, for
reference only.

95% intervals: 1,000 bootstrap resamples of individuals (pairs that share an
individual are not independent, so individuals, not pairs, are resampled).

Reads the per-pair tables written by 01_ancestry_aware_ibd.py; no recomputation.

Usage:
    python figure_code/figS7_ancestry_aware_ibd/03_pooled_ratio.py

Output:
    $FIGURE_DIR/ancestry_aware_ibd_pooled.png
    $TABLE_DIR/ancestry_aware_ibd_pooled.csv
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter

_root = next(p for p in Path(__file__).resolve().parents if (p / "config.py").exists())
sys.path.insert(0, str(_root))
from config import FIGURE_DIR, TABLE_DIR  # noqa: E402

ANCESTRIES = ["EUR", "AMR", "AFR"]
POPS = ["CLM", "MXL", "PEL", "PUR"]   # same order as Figure 4
LABELS = {"EUR": "European", "AMR": "Indigenous", "AFR": "African"}
COLORS = {"EUR": "#1f77b4", "AMR": "#daa520", "AFR": "#7b3f99"}   # same as S10
N_BOOT = 1000
SEED = 1


def pooled(df, w):
    """Pooled ratio per ancestry and for all ancestries, with pair weights w."""
    out = {}
    ibd_all = shared_all = 0.0
    for a in ANCESTRIES:
        i, s = (w * df[f"{a}_ibd_bp"]).sum(), (w * df[f"{a}_shared_bp"]).sum()
        out[a] = i / s if s > 0 else np.nan
        ibd_all += i
        shared_all += s
    out["ALL"] = ibd_all / shared_all
    return out


def main():
    rng = np.random.default_rng(SEED)
    rows = []
    for pop in POPS:
        path = TABLE_DIR / f"ancestry_aware_ibd_{pop}.csv.gz"
        if not path.exists():
            sys.exit(f"Missing {path}\nRun 01_ancestry_aware_ibd.py first.")
        df = pd.read_csv(path)
        ind1 = df["hap1"].str.rsplit("_", n=1).str[0]
        ind2 = df["hap2"].str.rsplit("_", n=1).str[0]
        inds = np.array(sorted(set(ind1) | set(ind2)))
        code = {v: k for k, v in enumerate(inds)}
        c1, c2 = ind1.map(code).to_numpy(), ind2.map(code).to_numpy()

        est = pooled(df, np.ones(len(df)))
        boot = []
        for _ in range(N_BOOT):
            # each individual's number of copies in the resample; a pair counts c1 * c2 times
            counts = np.bincount(rng.integers(0, len(inds), len(inds)), minlength=len(inds))
            boot.append(pooled(df, counts[c1] * counts[c2]))
        boot = pd.DataFrame(boot)
        for a in ANCESTRIES:
            rel = boot[a] / boot["ALL"]
            rows.append({"pop": pop, "ancestry": a, "n_individuals": len(inds), "n_pairs": len(df),
                         "pooled": est[a],
                         "pooled_lo": boot[a].quantile(0.025), "pooled_hi": boot[a].quantile(0.975),
                         "relative": est[a] / est["ALL"],
                         "relative_lo": rel.quantile(0.025), "relative_hi": rel.quantile(0.975)})
    table = pd.DataFrame(rows)
    table.to_csv(TABLE_DIR / "ancestry_aware_ibd_pooled.csv", index=False)
    with pd.option_context("display.float_format", "{:.3g}".format):
        print(table.to_string(index=False))

    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    x = np.arange(len(POPS))
    for k, a in enumerate(ANCESTRIES):
        t = table[table["ancestry"] == a].set_index("pop").loc[POPS]
        ax.errorbar(x + (k - 1) * 0.22, t["pooled"],
                    yerr=[t["pooled"] - t["pooled_lo"], t["pooled_hi"] - t["pooled"]],
                    fmt="o", ms=9, capsize=4, color=COLORS[a], label=LABELS[a])
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{100 * v:g}%"))
    ax.set_ylabel("Shared ancestry covered by IBD", fontsize=15)
    ax.set_xticks(x)
    ax.set_xticklabels(POPS, fontsize=15)
    ax.tick_params(axis="y", labelsize=12)
    ax.legend(title="Ancestry", fontsize=12, title_fontsize=12)
    fig.tight_layout()
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    out = FIGURE_DIR / "ancestry_aware_ibd_pooled.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print(f"wrote {out}\nwrote {TABLE_DIR / 'ancestry_aware_ibd_pooled.csv'}")


if __name__ == "__main__":
    main()
