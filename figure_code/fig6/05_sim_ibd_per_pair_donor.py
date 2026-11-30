#!/usr/bin/env python3
"""Figure S7 redrawn for the single 10% European donor model (the donor
simulations used in Figure S11), with the same statistics as S7.

Same as 03_plot_sim_ibd_per_pair.py + 04_sim_ibd_stats.py, except the
admixed populations come from the eur_donor simulations instead of the
standard (no_bottleneck_donor) ones. Nothing in the S7 scripts changes.

IBS: taken from the donor simulations if they sampled IBS. If they did not
(IBS is only sampled when 01_simulate.py was run with --with-ibs), IBS is
taken from the standard simulation of the same population and replicate.
IBS has the same history in both models (the donor splits off from it), so
its IBD distribution is the same; but the two samples then come from
different simulations, so the test against IBS is a Mann-Whitney U test on
the per-replicate means instead of S7's paired Wilcoxon signed-rank test.
The output says which was used.

Also compares each population's donor values with its standard-model values
(Mann-Whitney U on per-replicate means), if the S7 replicate table exists.

Usage:
    python figure_code/fig6/05_sim_ibd_per_pair_donor.py --reps 5      # quick look
    sbatch -J donor_box run.script figure_code/fig6/05_sim_ibd_per_pair_donor.py
    python figure_code/fig6/05_sim_ibd_per_pair_donor.py --replot      # redraw only

Output:
    $FIGURE_DIR/IBD_simmed_boxplots_donor.png
    $TABLE_DIR/IBD_boxplots_sims_donor.csv              same columns as the S7 table
    $TABLE_DIR/IBD_boxplots_sims_donor_pairs.npz        every pair's IBD, for --replot
    $TABLE_DIR/IBD_boxplots_sims_donor_replicates.csv   per-replicate means
    $TABLE_DIR/IBD_boxplots_sims_donor_stats.csv        vs IBS, and vs the standard model
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from scipy.stats import mannwhitneyu, wilcoxon

_root = next(p for p in Path(__file__).resolve().parents if (p / "config.py").exists())
sys.path.insert(0, str(_root))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from config import FIGURE_DIR, SIM_DIR, TABLE_DIR  # noqa: E402

DONOR = "eur_donor"
STANDARD = "no_bottleneck_donor"
ADMIXED = ["CLM", "MXL", "PEL", "PUR"]
# same order and colours as Figures S6 and S7
LABELS = ["IBS", "CLM", "MXL", "PEL", "PUR"]
COLORS = ["#1f4e79", "#A3D9FF", "#DA3E52", "#96E6B3", "#7E6B8F"]
STATS = ["mean_all", "mean_nonzero"]
OUT = "IBD_boxplots_sims_donor"


def holm(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 0.0
    for rank, k in enumerate(order):
        running = max(running, min(1.0, (len(p) - rank) * p[k]))
        adj[k] = running
    return adj


def tree(folder, pop, i):
    return SIM_DIR / folder / "tree_seqs" / f"{pop}_rep{i}.ts.gz"


def rep_row(pop, lab, i, v, ibs_from):
    a = np.asarray(v)
    return {"simulation": pop, "sample": lab, "rep": i, "ibs_from": ibs_from,
            "n_pairs": len(a), "n_nonzero": int((a > 0).sum()),
            "mean_all": a.mean(),
            "mean_nonzero": a[a > 0].mean() if (a > 0).any() else np.nan}


def compute(reps):
    import tskit
    from sim_ibd import ibd_pairs

    missing = [tree(DONOR, p, i) for p in ADMIXED for i in range(1, reps + 1)
               if not tree(DONOR, p, i).exists()]
    if missing:
        sys.exit(f"{len(missing)} donor tree sequence(s) missing for {reps} replicates, e.g.:\n  "
                 + "\n  ".join(map(str, missing[:5])) + "\nRun fewer replicates with --reps.")

    pairs = {lab: [] for lab in LABELS}
    rows = []
    for pop in ADMIXED:
        for i in range(1, reps + 1):
            if i % 50 == 0 or i == 1:
                print(f"{pop}: replicate {i}/{reps}", flush=True)
            ts = tskit.load(tree(DONOR, pop, i))
            v = ibd_pairs(ts, pop)
            pairs[pop] += v
            rows.append(rep_row(pop, pop, i, v, ""))

            ibs = ibd_pairs(ts, "IBS")
            ibs_from = "donor"
            if not ibs:   # IBS not sampled in the donor run
                std = tree(STANDARD, pop, i)
                if not std.exists():
                    sys.exit(f"The donor simulations have no IBS samples and {std} is missing.")
                ibs = ibd_pairs(tskit.load(std), "IBS")
                ibs_from = "standard"
            pairs["IBS"] += ibs
            rows.append(rep_row(pop, "IBS", i, ibs, ibs_from))
    return pairs, pd.DataFrame(rows)


def table(pairs):
    rows = []
    for lab in LABELS:
        v = np.array(pairs[lab])
        rows.append({"Population": lab, "Total pairs": len(v),
                     "Pairs with 0 IBD": int((v == 0).sum()),
                     "Mean IBD across all pairs": v.mean(),
                     "Mean IBD excluding 0-IBD pairs": v[v > 0].mean() if (v > 0).any() else np.nan})
    return pd.DataFrame(rows)


def stats(reps):
    rows = []
    paired = (reps.loc[reps["sample"] == "IBS", "ibs_from"] == "donor").all()
    std_path = TABLE_DIR / "IBD_boxplots_sims_standard_replicates.csv"
    std = pd.read_csv(std_path) if std_path.exists() else None
    for stat in STATS:
        block = []
        for pop in ADMIXED:
            sim = reps[reps["simulation"] == pop]
            w = sim.pivot(index="rep", columns="sample", values=stat)[[pop, "IBS"]].dropna()
            d = (w[pop] - w["IBS"]).to_numpy()
            if paired:
                test, p = "Wilcoxon signed-rank (paired by replicate)", wilcoxon(d).pvalue if np.any(d != 0) else 1.0
            else:
                test, p = "Mann-Whitney U (IBS from standard runs)", mannwhitneyu(w[pop], w["IBS"]).pvalue
            r = {"statistic": stat, "population": pop, "n_replicates": len(w),
                 "donor_value": w[pop].mean(), "IBS_value": w["IBS"].mean(),
                 "difference_vs_IBS": d.mean(), "test_vs_IBS": test, "p_vs_IBS": p}
            if std is not None:
                s = std[(std["simulation"] == pop) & (std["sample"] == pop)][stat].dropna()
                r.update({"standard_value": s.mean(),
                          "donor_minus_standard": w[pop].mean() - s.mean(),
                          "p_vs_standard": mannwhitneyu(w[pop], s).pvalue})
            block.append(r)
        for key in ("p_vs_IBS", "p_vs_standard"):
            if key in block[0]:
                for r, adj in zip(block, holm([r[key] for r in block])):
                    r[key + "_holm"] = adj
        rows += block
    return pd.DataFrame(rows)


def plot(pairs):
    # identical styling to Figure S7 (03_plot_sim_ibd_per_pair.py)
    fig, ax = plt.subplots(figsize=(8, 6))
    box = ax.boxplot([[x for x in pairs[lab] if x > 0] for lab in LABELS],
                     patch_artist=True, showfliers=False)
    ax.set_xticks(range(1, len(LABELS) + 1))
    ax.set_xticklabels(LABELS, fontsize=15)
    ax.tick_params(axis="y", labelsize=13)
    for patch, color in zip(box["boxes"], COLORS):
        patch.set_facecolor(color)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_ylabel("Total IBD (cM) per pair", fontsize=16)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    out = FIGURE_DIR / "IBD_simmed_boxplots_donor.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reps", type=int, default=1000)
    ap.add_argument("--replot", action="store_true")
    args = ap.parse_args()
    saved = TABLE_DIR / f"{OUT}_pairs.npz"

    if args.replot:
        if not saved.exists():
            sys.exit(f"Missing {saved}; run once without --replot first.")
        d = np.load(saved)
        plot({lab: d[lab] for lab in LABELS})
        return

    pairs, reps = compute(args.reps)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    t = table(pairs)
    print("\n" + t.round(4).to_string(index=False))
    t.to_csv(TABLE_DIR / f"{OUT}.csv", index=False)
    reps.to_csv(TABLE_DIR / f"{OUT}_replicates.csv", index=False)
    np.savez_compressed(saved, **{lab: np.array(pairs[lab]) for lab in LABELS})
    print(f"\nIBS taken from: {sorted(reps.loc[reps['sample'] == 'IBS', 'ibs_from'].unique())}")
    s = stats(reps)
    print("\n" + s.round(4).to_string(index=False))
    s.to_csv(TABLE_DIR / f"{OUT}_stats.csv", index=False)
    plot(pairs)


if __name__ == "__main__":
    main()
