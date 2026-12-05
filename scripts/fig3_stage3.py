#!/usr/bin/env python3
"""Figure 3 (Stage 3 balanced accuracy per cohort) and Figure S1 (case-fraction and batch-size
sensitivity on D and E): outputs/figures/fig3_stage3.pdf and fig2_sensitivity.pdf."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from style import AQUA, BLUE, COL, INK2, ORANGE, RESULTS, RULE, header, save


def sensitivity() -> None:
    sens = pd.read_csv(RESULTS / "development/sensitivity_summary.csv")
    sens = sens[sens.representation == "expression"]
    cf = sens[sens.design == "casefraction"]
    levels = sorted(cf.level.unique())
    complete = cf.groupby("study_id")["level"].nunique()
    fixed = complete[complete == len(levels)].index  # the 11 cohorts feasible at every case fraction
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.55))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.74, bottom=0.19, wspace=0.28)
    series = (("MIX", BLUE, "o", "MIX"), ("CBT", AQUA, "s", "ComBat (ref.)"), ("QNT", ORANGE, "^", "quantile"), ("FROZEN", INK2, "o", "fixed threshold"))
    designs = [("casefraction", cf[cf.study_id.isin(fixed)], "a  Case fraction", "target case fraction",
                [0.25, 0.35, 0.45, 0.55, 0.65, 0.75], ["0.25", "0.35", "0.45", "0.55", "0.65", "0.75"]),
               ("batchsize", sens[sens.design == "batchsize"], "b  Batch size", "unlabelled batch size n",
                list(range(4, 25, 4)), [str(n) for n in range(4, 25, 4)])]
    for a, (design, data, title, xlabel, ticks, labels) in zip(axes, designs):
        s = data.groupby(["level", "method"]).mean_ba.mean().unstack()
        for method, colour, marker, label in series:
            hollow = method == "FROZEN"
            a.plot(s.index, s[method], color=colour, lw=1.5, marker=marker, ms=4, mfc="white" if hollow else colour,
                   mec=colour if hollow else "white", mew=0.9 if hollow else 0.6, label=label, solid_capstyle="round")
        a.set_ylim(0.70, 0.95)  # same scale in both panels
        a.set_yticks([0.70, 0.75, 0.80, 0.85, 0.90, 0.95], ["0.70", "0.75", "0.80", "0.85", "0.90", "0.95"])
        a.set_ylabel("mean BA")
        a.set_xlabel(xlabel)
        a.set_xticks(ticks, labels)
        a.set_xticks(sorted(s.index), minor=True)  # a tick at every evaluated level
        a.tick_params(axis="x", which="minor", length=2, width=0.6, color=INK2)
        pad = 0.04 * (s.index.max() - s.index.min())
        a.set_xlim(s.index.min() - pad, s.index.max() + pad)
        header(a, title)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=4, bbox_to_anchor=(0.53, 1.0),
               handlelength=1.8, columnspacing=1.4)
    save(fig, "fig2_sensitivity.pdf")


def stage3() -> None:
    m = pd.read_csv(RESULTS / "stage3/metrics.csv")
    m = m[~m.cohort.str.contains("__")]
    info = pd.read_csv(RESULTS / "stage3/cohort_estimators.csv").set_index("cohort")
    wide = m.pivot_table(index="cohort", columns="method", values="balanced_accuracy")
    wide["ceiling"] = m[m.method == "FROZEN"].set_index("cohort").ba_ceiling
    # whole-cohort BG14 (equal-variance rule)
    ev = pd.read_csv(RESULTS / "tabpfn/cohort_metrics.csv")
    wide["BG14"] = ev[(ev.stage == 3) & (ev.arm == "PEXP_BG14")].set_index("cohort").ba.reindex(wide.index)
    wide = wide.sort_values(["FROZEN", "MIX"], ascending=[True, True])

    fig, ax = plt.subplots(figsize=(COL, 5.1))
    fig.subplots_adjust(left=0.37, right=0.97, top=0.865, bottom=0.077)
    ax.grid(axis="x", visible=True)
    ax.grid(axis="y", visible=False)
    y = np.arange(len(wide))
    for yi, (cohort, r) in zip(y, wide.iterrows()):
        ax.plot([r.FROZEN, r.MIX], [yi, yi], color=RULE, lw=2.2, zorder=1, solid_capstyle="round")
        ax.plot([r.ceiling], [yi], marker="|", ms=7, mew=1.2, color=INK2, zorder=2)
        if info.loc[cohort, "mix_status"] == "fallback_frozen":
            ax.text(max(r.FROZEN, r.MIX, r.CBT, r.BG14, r.ceiling) + 0.02, yi, "abstained", va="center", color=INK2)
    ax.scatter(wide.FROZEN, y, s=24, facecolor="white", edgecolor=INK2, linewidth=1.0, zorder=3, label="fixed threshold")
    ax.scatter(wide.MIX, y, s=26, color=BLUE, edgecolor="white", linewidth=0.8, zorder=4, label="label-free MIX")
    ax.scatter(wide.BG14, y, s=26, marker="^", color=ORANGE, edgecolor="white", linewidth=0.6, zorder=4, label="label-free BG14")
    # ComBat (reference comparator): hollow square on top, so it stays visible where it coincides with MIX
    ax.scatter(wide.CBT, y, s=34, marker="s", facecolor="none", edgecolor=AQUA, linewidth=1.0, zorder=5, label="ComBat (ref.)")
    ax.plot([], [], marker="|", ls="", color=INK2, ms=7, mew=1.2, label="best threshold (oracle)")
    ax.set_yticks(y, [f"{c} ({int(info.loc[c, 'n_participants'])})" for c in wide.index])
    ax.set_ylim(-0.7, len(wide) - 0.3)
    ax.set_xlim(0.45, 1.13)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("balanced accuracy")
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center", ncol=2, handletextpad=0.3, bbox_to_anchor=(0.5, 1.0))
    save(fig, "fig3_stage3.pdf")


if __name__ == "__main__":
    sensitivity()
    stage3()
