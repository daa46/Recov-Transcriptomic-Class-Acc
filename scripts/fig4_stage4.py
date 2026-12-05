#!/usr/bin/env python3
"""Figure 4 (Stage 4 gains with intervals) and Figure S2 (held-out gain by number of unlabelled
reference participants): outputs/figures/fig_stage4.pdf and fig_independent.pdf."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from style import AQUA, BLUE, COL, INK2, ORANGE, RESULTS, save


def stage4():
    data = pd.read_csv(RESULTS / "stage4/metrics.csv")
    data = data[~data.cohort.str.contains("__")]
    pivot = data.pivot(index="cohort", columns="method", values="balanced_accuracy")
    task = data.drop_duplicates("cohort").set_index("cohort").task
    boot = pd.read_csv(RESULTS / "stage4/bootstrap_mix.csv").set_index("cohort")
    cbt = pd.read_csv(RESULTS / "stage4/combat_intervals.csv").set_index("cohort")  # ComBat refitted in every draw
    pivot["task"] = task
    pivot = pivot.sort_values(["task", "FIXED"])
    fig, ax = plt.subplots(figsize=(COL, 3.3))
    fig.subplots_adjust(left=.33, right=.97, bottom=.16, top=.83)
    for y, (cohort, row) in enumerate(pivot.iterrows()):
        interval = boot.loc[cohort]
        ax.plot([interval.mix_minus_fixed_ba_lower, interval.mix_minus_fixed_ba_upper], [y + .17, y + .17], color=BLUE, lw=1)
        ax.plot(row.MIX-row.FIXED, y + .17, "o", color=BLUE, ms=4)
        ax.plot([cbt.loc[cohort, "lower"], cbt.loc[cohort, "upper"]], [y - .17, y - .17], color=AQUA, lw=1)
        ax.plot(row.CBT-row.FIXED, y - .17, "s", mfc="none", mec=AQUA, mew=1, ms=4.5)
    ax.axvline(0, color=INK2, lw=.8)
    ax.set_yticks(range(len(pivot)), [s.replace("GSE", "") + (" PSO" if task[s] == "psoriasis_skin" else " CD") for s in pivot.index])
    low = min(-.1, float(boot.mix_minus_fixed_ba_lower.min()), float(cbt.lower.min()), float((pivot.CBT-pivot.FIXED).min()))-.04
    high = max(.5, float(boot.mix_minus_fixed_ba_upper.max()), float(cbt.upper.max()))+.04
    ax.set_xlim(low, high); ax.set_xticks([-.25, 0, .25, .5]); ax.set_xlabel("BA gain over fixed threshold")
    ax.set_title("Stage 4: 10 psoriasis, 5 Crohn's cohorts", loc="left", pad=10, fontsize=9)
    handles = [plt.Line2D([], [], marker="o", color=BLUE),
               plt.Line2D([], [], marker="s", mfc="none", mec=AQUA, color=AQUA)]
    fig.legend(handles, ["MIX + 95% interval", "ComBat + 95% interval"], loc="upper center", bbox_to_anchor=(.5, 1), ncol=2, fontsize=9, columnspacing=.7)
    save(fig, "fig_stage4.pdf")


def heldout():
    data = pd.read_csv(RESULTS / "heldout/independent_summary.csv")
    fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.4), gridspec_kw={"wspace": .32})
    fig.subplots_adjust(left=.10, right=.98, bottom=.21, top=.80)
    for common, color, marker, label in [("common", BLUE, "o", "same cohorts at all sizes"), ("eligible", ORANGE, "s", "all eligible cohorts")]:
        g = data[(data.stage == "pooled") & (data.cohort_set == common)].sort_values("reference_n")
        x = g.reference_n.to_numpy()
        axes[0].errorbar(x, g.delta_ba, yerr=np.array([g.delta_ba-g.ci_lower, g.ci_upper-g.delta_ba]), color=color, marker=marker, ms=4, capsize=2, label=label)
        axes[1].plot(x, g.abstained, marker=marker, color=color, ms=4)
    axes[0].axhline(0, color=INK2, lw=.8)
    axes[0].set_ylabel("Held-out BA gain")
    axes[1].set_ylabel("Abstention")
    axes[1].set_ylim(0, 1); axes[1].set_yticks([0, .5, 1])
    for ax in axes:
        ax.set_xticks([8, 16, 24, 32]); ax.set_xlabel("Unlabelled reference participants")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.5, 1), ncol=2, borderaxespad=0, fontsize=9, handlelength=1)
    save(fig, "fig_independent.pdf")


if __name__ == "__main__":
    stage4()
    heldout()
