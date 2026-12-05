#!/usr/bin/env python3
"""Figure 2 and Table S25: whole-cohort recovery for the linear classifier and TabPFN.

Mean balanced accuracy with the original threshold, MIX and BG14 for Stages 1-2 (E) and Stages 3-5,
with paired cohort-bootstrap intervals for the gains. Writes outputs/figures/fig_recovery_two_models.pdf
and outputs/tables/s_whole_cohort.tex.
"""
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
TABLE = ROOT / "outputs/tables/s_whole_cohort.tex"
FIGURE = ROOT / "outputs/figures/fig_recovery_two_models.pdf"
COLORS = {"FIXED": "#858c94", "MIX": "#2267aa", "BG14": "#7b4ea3"}
INK, MUTED, GRID = "#26323e", "#5f6d7b", "#e5eaf0"
ROWS = [("E", "Earlier cohorts†", "Stages 1–2", 5, 158),
        (3, "New cohorts", "Stage 3", 22, 1404),
        (4, "Additional diseases", "Stage 4", 15, 318),
        (5, "Colon to ileum", "Stage 5", 6, 436)]


def exact_mean(rows):
    """Mean balanced accuracy, computed exactly from the confusion counts."""
    values = [(Fraction(int(r.tp), int(r.cases)) + Fraction(int(r.tn), int(r.controls))) / 2 for r in rows.itertuples()]
    return float(sum(values, Fraction(0)) / len(values))


def interval(row):
    return {"difference": float(row.difference), "lower": float(row.lower), "upper": float(row.upper)}


def stage_values(model, stage, s34, p34, ileum, ileum_pairs):
    if model == "linear":
        data = s34[(s34.stage == stage) & (s34.family == "PEXP")].copy() if stage < 5 else ileum.copy()
        data["method"] = data.arm.str.replace("PEXP_", "", regex=False).replace({"FROZEN": "FIXED"})
    else:
        data = s34[(s34.stage == stage) & (s34.family == "TPF")].copy() if stage < 5 else ileum.copy()
        data["method"] = data.arm.str.replace("TPF_", "", regex=False).replace({"FROZEN": "FIXED"})
    means = {method: exact_mean(data[data.method == method]) for method in ["FIXED", "MIX", "BG14"]}
    gains = {}
    for method, contrast in [("MIX", "P1"), ("BG14", "P2")]:
        if stage == 5:
            row = ileum_pairs[(ileum_pairs.arm_a == method) & (ileum_pairs.arm_b == "FIXED")]
        elif model == "linear":
            row = p34[(p34.stage == stage) & (p34.arm_a == f"PEXP_{method}") & (p34.arm_b == "PEXP_FROZEN")]
        else:
            row = p34[(p34.stage == stage) & (p34.contrast == contrast)]
        gains[method] = interval(row.iloc[0])
    return {"mean_ba": means, "gain": gains}


def stages_1_2():
    linear = pd.read_csv(RESULTS / "development/bg14_stage1_2_cohorts.csv")
    linear_summary = json.loads((RESULTS / "development/bg14_summary.json").read_text())["E"]
    tabpfn = pd.read_csv(RESULTS / "development/tabpfn_stage1_2_cohorts.csv")
    tabpfn_summary = json.loads((RESULTS / "development/tabpfn_stage1_2_summary.json").read_text())
    out = {}
    for model, table in [("linear", linear), ("tabpfn", tabpfn)]:
        means = {m.upper(): float(table[f"ba_{m}"].mean()) for m in ["fixed", "mix", "bg14"]}
        if model == "linear":
            saved = {m.upper(): (linear_summary[m]["gain"], *linear_summary[m]["gain_interval"]) for m in ["mix", "bg14"]}
        else:
            saved = {m.upper(): (tabpfn_summary["gains"][m]["gain"], *tabpfn_summary["gains"][m]["interval"])
                     for m in ["mix", "bg14"]}
        gains = {method: {"difference": d, "lower": low, "upper": high} for method, (d, low, high) in saved.items()}
        out[model] = {"mean_ba": means, "gain": gains}
    return out


def collect():
    s34, p34 = pd.read_csv(RESULTS / "tabpfn/cohort_metrics.csv"), pd.read_csv(RESULTS / "tabpfn/paired_results.csv")
    stage5 = {"linear": (pd.read_csv(RESULTS / "stage5/linear_cohort_metrics.csv"),
                         pd.read_csv(RESULTS / "stage5/linear_paired_results.csv")),
              "tabpfn": (pd.read_csv(RESULTS / "stage5/tabpfn_cohort_metrics.csv"),
                         pd.read_csv(RESULTS / "stage5/tabpfn_paired_results.csv"))}
    e = stages_1_2()
    data = {"linear": {"E": e["linear"]}, "tabpfn": {"E": e["tabpfn"]}}
    for model in data:
        for stage in [3, 4, 5]:
            data[model][stage] = stage_values(model, stage, s34, p34, *stage5[model])
    return data


def write_table(data):
    def num(x):
        text = f"{x:.3f}"
        return "$-$" + text[1:] if text.startswith("-") else text

    def gain(g):
        return f"{g['difference']:+.3f} [{num(g['lower'])}, {num(g['upper'])}]"

    lines = []
    for model, heading in [("linear", r"\textit{Linear}"), ("tabpfn", r"\textit{TabPFN}$^{\dagger}$")]:
        lines.append(r"\multicolumn{7}{@{}l}{" + heading + r"} \\")
        for i, (key, _, stages, cohorts, people) in enumerate(ROWS):
            d = data[model][key]
            label = stages.replace("–", "--") + (r"$^{\dagger}$" if key == "E" and model == "linear" else "")
            end = r" \\\midrule" if model == "linear" and i == len(ROWS) - 1 else r" \\"
            lines.append(f"{label} & {cohorts} / {people:,} & {d['mean_ba']['FIXED']:.3f} & {d['mean_ba']['MIX']:.3f} & "
                         f"{gain(d['gain']['MIX'])} & {d['mean_ba']['BG14']:.3f} & {gain(d['gain']['BG14'])}{end}")
    tpf = json.loads((RESULTS / "tabpfn/summary.json").read_text())["stages"]
    material = " and ".join(f"{tpf[s]['TPF_n_material']}/{tpf[s]['cohorts']} Stage-{s}" for s in ("3", "4"))
    text = "\n".join([
        r"\begin{table*}[t]\centering\small\setlength{\tabcolsep}{5pt}",
        r"\begin{tabular}{@{}lrrrlrl@{}}\toprule",
        r"Evaluation & Cohorts / people & Fixed BA & MIX BA & MIX gain [95\% CI] & BG14 BA$^{\dagger}$ & "
        r"BG14 gain [95\% CI] \\\midrule",
        *lines,
        r"\bottomrule\end{tabular}",
        r"\caption{Exact values behind main-text Figure~2: thresholds fitted on each whole unlabelled cohort. Linear "
        r"Stages~3--5 were fixed in advance; Stages~1--2 are five earlier external cohorts (E). TabPFN v2 "
        r"\citep{hollmann2025accurate} used the same cohorts, with material loss (fixed BA at least 0.10 below the best "
        f"threshold) in {material} cohorts, and no loss exceeding 0.05 BA. " r"$^{\dagger}$Additional analyses: "
        r"Stages~1--2, all TabPFN results and BG14 except linear Stage~5, where it was pre-specified. Gain intervals use "
        r"10,000 paired cohort-bootstrap draws; the main-text Stage-3/4 Results paragraphs report hierarchical "
        r"cohort/participant-bootstrap intervals. Decision rule: main-text Table~1; Stage-5 details: "
        r"Section~\ref{sec:stage5}.}",
        r"\label{tab:s_whole_cohort}",
        r"\end{table*}", ""])
    TABLE.parent.mkdir(parents=True, exist_ok=True)
    TABLE.write_text(text)


def draw(data):
    plt.rcParams.update({
        "font.family": "Nimbus Sans", "font.size": 9, "pdf.fonttype": 42,
        "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUTED,
        "ytick.color": MUTED, "axes.edgecolor": "#a8b2bd", "axes.linewidth": .5,
    })
    W, H = 7.0, 3.22
    fig = plt.figure(figsize=(W, H), dpi=300, facecolor="white")
    handles = [plt.Line2D([], [], color=COLORS[m], marker="o", linestyle="none", markersize=4,
                          label={"FIXED": "Original threshold", "MIX": "MIX", "BG14": "BG14"}[m])
               for m in ["FIXED", "MIX", "BG14"]]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, 1.0), ncol=3, frameon=False,
               handlelength=.7, handletextpad=.3, columnspacing=.9, borderaxespad=0, fontsize=9)
    centers = [6., 4., 2., 0.]
    left0, width, gap = 1.42, 2.55, .45
    for col, (model, title) in enumerate([("linear", "Linear classifier (primary)"), ("tabpfn", "TabPFN (additional analysis)")]):
        x0 = (left0 + col*(width+gap)) / W
        ax = fig.add_axes([x0, 1.52/H, width/W, 1.28/H])
        gx = fig.add_axes([x0, .36/H, width/W, .78/H])
        ax.set_title(title, fontsize=9, weight="bold", pad=4, color=INK)
        for y, (key, name, stages, n_cohorts, _) in zip(centers, ROWS):
            d = data[model][key]
            original = d["mean_ba"]["FIXED"]*100
            ax.plot(original, y, "o", color=COLORS["FIXED"], ms=4.5, zorder=4)
            ax.text(original, y+.42, f"{original:.1f}", ha="center", va="bottom", color=COLORS["FIXED"], fontsize=9)
            for method, offset in [("MIX", .42), ("BG14", -.42)]:
                value = d["mean_ba"][method]*100
                ax.plot([original, value], [y, y+offset], color=COLORS[method], alpha=.3, lw=.9)
                ax.plot(value, y+offset, "o", color=COLORS[method], ms=4.5, zorder=4)
                ax.text(value+1.5, y+offset, f"{value:.1f}", va="center", ha="left",
                        color=COLORS[method], fontsize=9, weight="bold")
            if col == 0:
                ax.text(-.04, y, f"{name}\n{stages}: {n_cohorts} cohorts", transform=ax.get_yaxis_transform(),
                        va="center", ha="right", fontsize=9, linespacing=1.2)
            for method, offset in [("MIX", .4), ("BG14", -.4)]:
                g = d["gain"][method]
                v, low, high = [100*g[k] for k in ["difference", "lower", "upper"]]
                gx.errorbar(v, y+offset, xerr=[[v-low], [high-v]], fmt="o", color=COLORS[method],
                            ms=3, capsize=1.7, lw=.8, zorder=3)
        ax.set_xlim(50, 104)
        ax.set_ylim(-.85, 7.35)
        ax.set_xticks([50, 75, 100])
        ax.set_yticks([])
        ax.set_xlabel("Mean balanced accuracy (%)", fontsize=9, labelpad=2)
        gx.axvline(0, color="#a8b2bd", lw=.6)
        gx.set_xlim(-2, 35)
        gx.set_ylim(-.9, 6.9)
        gx.set_xticks([0, 10, 20, 30])
        gx.set_yticks(centers, [r[2] for r in ROWS] if col == 0 else [])
        gx.set_xlabel("Mean BA gain (percentage points)", fontsize=9, labelpad=2)
        for a in (ax, gx):
            a.grid(axis="x", color=GRID, lw=.5)
            a.set_axisbelow(True)
            a.tick_params(axis="both", length=0, pad=2, labelsize=9)
            a.spines[["top", "left", "right"]].set_visible(False)
    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as temp:
        tmp = Path(temp) / "figure.pdf"
        fig.savefig(tmp, metadata={"CreationDate": None, "ModDate": None})
        subprocess.run(["gs", "-q", "-o", str(FIGURE), "-dNoOutputFonts", "-dCompatibilityLevel=1.5",
                        "-dOmitInfoDate", "-dOmitID", "-dOmitXMP", "-sDEVICE=pdfwrite", str(tmp)], check=True)
    plt.close(fig)


if __name__ == "__main__":
    values = collect()
    write_table(values)
    draw(values)
