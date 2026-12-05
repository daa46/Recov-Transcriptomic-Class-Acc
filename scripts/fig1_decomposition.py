#!/usr/bin/env python3
"""Figure 1: accuracy lost by the fixed threshold, split into the part recovered by re-thresholding
and the part that remains (outputs/figures/fig_decomposition_main.pdf)."""
import subprocess
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = ROOT / "outputs" / "figures" / "fig_decomposition_main.pdf"
BLUE, ORANGE, INK, MUTED = "#2263A6", "#D27832", "#27313B", "#56616B"
DISEASE_NAMES = {
    "ad_skin": "Atopic\ndermatitis",
    "active_uc_colon": "Ulcerative\ncolitis",
    "ra_synovium": "Rheumatoid\narthritis",
    "psoriasis_skin": "Psoriasis",
    "cd_colon": "Crohn’s\ndisease",
    "cd_ileum": "Crohn’s\ndisease",
}
PANELS = [
    ("D", "Development", "9 held-out-study splits", ["ad_skin", "active_uc_colon", "ra_synovium"]),
    ("E", "Stages 1–2", "5 earlier cohorts", ["ad_skin", "active_uc_colon", "ra_synovium"]),
    ("S3", "Stage 3", "22 cohorts", ["ad_skin", "active_uc_colon"]),
    ("S4", "Stage 4", "15 cohorts", ["psoriasis_skin", "cd_colon"]),
    ("S5", "Stage 5: ileum", "6 cohorts", ["cd_ileum"]),
]
# Bar width and centre-to-centre spacing in points.
BAR_WIDTH, BAR_PITCH = 2.82, 3.55


def read(path):
    return pd.read_csv(RESULTS / path, float_precision="round_trip")


def prepare():
    cols = ["boundary_set", "study_id", "ba_frozen", "operating_point_loss", "ranking_residual"]
    development = read("development/decomposition.csv")
    development = development[development.representation == "expression"]
    s3 = read("stage3/ph1_decomposition.csv")
    s3 = s3[s3.pipeline == "P-EXP"].rename(columns={"cohort": "study_id"}).assign(boundary_set="S3")
    s4 = read("stage4/decomposition.csv")
    s4 = s4[s4.pipeline == "P-EXP"].rename(columns={"cohort": "study_id"}).assign(boundary_set="S4")
    s5 = read("stage5/linear_cohort_metrics.csv")
    s5 = s5[s5.arm == "FIXED"].rename(columns={"cohort": "study_id", "ba": "ba_frozen",
                                               "threshold_placement_loss": "operating_point_loss"}).assign(boundary_set="S5")
    data = pd.concat([development[cols], s3[cols], s4[cols], s5[cols]], ignore_index=True)
    data["initial"] = 100 * (1 - data.ba_frozen)
    data["reduced"] = 100 * data.operating_point_loss.clip(lower=0)
    data["remaining"] = 100 * np.minimum(data.ranking_residual, 1 - data.ba_frozen)
    data["actual_after"] = 100 * data.ranking_residual

    # Disease of each cohort
    stage34 = read("tabpfn/cohort_metrics.csv")
    stage34 = stage34[stage34.arm == "PEXP_FROZEN"].rename(columns={"cohort": "study_id"})
    stage34["boundary_set"] = stage34.stage.map({3: "S3", 4: "S4"})
    tasks = pd.concat([development[["boundary_set", "study_id", "task"]],
                       stage34[["boundary_set", "study_id", "task"]],
                       data[data.boundary_set == "S5"][["boundary_set", "study_id"]].assign(task="cd_ileum")],
                      ignore_index=True)
    data = data.merge(tasks, on=["boundary_set", "study_id"], validate="one_to_one")
    data["signed_change_pp"] = 100 * (1 - data.ranking_residual) - 100 * data.ba_frozen
    return data


def arrange(data):
    panels = []
    for key, title, count, tasks in PANELS:
        groups = [data[(data.boundary_set == key) & (data.task == task)].sort_values(["ba_frozen", "study_id"], kind="stable")
                  for task in tasks]
        panels.append((key, title, count, list(zip(tasks, groups))))
    return panels


def draw(panels):
    plt.rcParams.update({"font.family": "Nimbus Sans", "font.size": 9, "pdf.fonttype": 42,
        "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#BAC4CC",
        "ytick.color": "#56616B", "axes.spines.top": False, "axes.spines.right": False,
        "axes.spines.left": False, "axes.linewidth": .6, "ytick.major.size": 0,
        "legend.frameon": False, "axes.axisbelow": True})
    fig = plt.figure(figsize=(7.0, 2.20), dpi=300)
    normal = FontProperties(family="Nimbus Sans", size=9)
    disease_font = FontProperties(family="Nimbus Sans Narrow", size=9)
    renderer = fig.canvas.get_renderer()

    def text_width(text, font):
        return max(renderer.get_text_width_height_descent(line, font, False)[0] * 72 / fig.dpi
                   for line in text.split("\n"))

    layouts = []
    for key, title, count, groups in panels:
        spans = [max(text_width(DISEASE_NAMES[task], disease_font) + 3, len(group) * BAR_PITCH)
                 for task, group in groups]
        width = max(sum(spans) + 3 * (len(groups)-1), text_width(title, normal)+3, text_width(count, normal)+3)
        layouts.append((width, spans))
    available = 504 - 32 - 3 - 4*3
    extra = (available - sum(w for w, _ in layouts)) / 5
    left = 32.
    for (key, title, count, groups), (minimum, spans) in zip(panels, layouts):
        width = minimum + extra
        ax = fig.add_axes([left/504, .265, width/504, .395])
        ax.set_xlim(0, width)
        ax.set_ylim(0, .57)
        ax.set_yticks([0, .1, .2, .3, .4, .5], ["0", "0.1", "0.2", "0.3", "0.4", "0.5"])
        ax.tick_params(axis="y", pad=2)
        if key == "D":
            ax.set_ylabel("accuracy lost (1 - BA)", fontsize=9, labelpad=3)
        else:
            ax.tick_params(labelleft=False)
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
        ax.grid(axis="y", color="#E4E9ED", linewidth=.45)
        ax.text(0, 1.34, title, transform=ax.transAxes, fontproperties=normal, va="bottom")
        ax.text(0, 1.13, count, transform=ax.transAxes, fontproperties=normal, va="bottom")
        cursor = .5*(width - sum(spans) - 3*(len(groups)-1))
        for (task, group), span in zip(groups, spans):
            n = len(group)
            x = cursor + span/2 + (np.arange(n) - (n-1)/2)*BAR_PITCH
            ax.bar(x, group.reduced/100, width=BAR_WIDTH, color=BLUE, linewidth=0, zorder=2)
            ax.bar(x, group.remaining/100, bottom=group.reduced/100, width=BAR_WIDTH,
                   color=ORANGE, edgecolor="white", linewidth=.16, zorder=2)
            worse = group.signed_change_pp < -1e-10
            ax.scatter(x[worse], group.loc[worse, "actual_after"]/100, marker="+",
                       s=13, color=INK, linewidths=.65, zorder=4)
            trans = ax.get_xaxis_transform()
            # One baseline per disease group at zero, in place of the axis line.
            ax.plot([cursor, cursor+span], [0, 0], color="#A8B5BE", lw=.55, transform=trans, clip_on=False, zorder=1.5)
            ax.text(cursor+span/2, -.085, DISEASE_NAMES[task], transform=trans,
                    ha="center", va="top", fontproperties=disease_font, linespacing=1.1)
            cursor += span+3
        left += width+3
    handles = [Patch(facecolor=BLUE, label="Loss reduced"),
               Patch(facecolor=ORANGE, label="Original loss not reduced"),
               Line2D([], [], linestyle="none", marker="+", markersize=5,
                      markeredgewidth=.7, color=INK, label="Actual loss when adjustment worsens")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(32/504, .995), borderaxespad=0, ncol=3,
               fontsize=9, handlelength=1, handletextpad=.4, columnspacing=1)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as temp:
        raw = Path(temp) / "figure1.pdf"
        fig.savefig(raw, metadata={"CreationDate": None, "ModDate": None})
        subprocess.run(["gs", "-q", "-o", str(OUT), "-dNoOutputFonts", "-dCompatibilityLevel=1.5",
                        "-dOmitInfoDate", "-dOmitID", "-dOmitXMP", "-sDEVICE=pdfwrite", str(raw)], check=True)
    plt.close(fig)


if __name__ == "__main__":
    draw(arrange(prepare()))
