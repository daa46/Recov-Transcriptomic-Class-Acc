#!/usr/bin/env python3
"""Tables S3, S13 and S19: where accuracy is lost in Stage 4, the Stage 4 post hoc summaries and Stage 4 without the
residual-valued psoriasis development study (outputs/tables/)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from tables_supplement import table

ROOT = Path(__file__).resolve().parent.parent
R = ROOT / "results" / "stage4"


def interval(lo: float, hi: float) -> str:
    return f"[{lo:.3f}, {hi:.3f}]"


def stage4_posthoc() -> None:
    p = json.loads((R / "pooled.json").read_text())
    alarm = pd.read_csv(R / "alarm_auroc.csv").set_index("set")
    dec = pd.read_csv(R / "decomposition_summary.csv").set_index("pipeline")
    rows = [
        ("Mean $\\Delta$BA, all 15 (hierarchical bootstrap)", f"{p['mean_delta_ba_all']:.3f}", interval(*p["mean_delta_ba_all_95ci"])),
        (f"Mean $\\Delta$BA, {p['n_material']} material-loss", f"{p['mean_delta_ba_material']:.3f}", interval(*p["mean_delta_ba_material_95ci"])),
        (f"Improved / unchanged / worsened (sign test p={p['sign_test_p_two_sided']:.3f})",
         f"{p['improved_gt_0.02']}/{p['unchanged']}/{p['worsened_lt_-0.02']}", ""),
        ("Median R, material-loss (pre-specified statistic)", f"{p['median_R_material']:.3f}", interval(*p["median_R_material_95ci"])),
        ("Mean R, material-loss", f"{p['mean_R_material']:.3f}", interval(*p["mean_R_material_95ci"])),
        ("Pooled R, material-loss", f"{p['pooled_R_material']:.3f}", interval(*p["pooled_R_material_95ci"])),
        ("Alarm statistic as a score, AUROC for material loss, Stage 4", f"{alarm.auroc['S4']:.3f}", interval(alarm.ci_lower["S4"], alarm.ci_upper["S4"])),
        (f"Alarm AUROC, all {int(alarm.boundaries['E+S3+S4'])} cohorts outside development", f"{alarm.auroc['E+S3+S4']:.3f}",
         interval(alarm.ci_lower["E+S3+S4"], alarm.ci_upper["E+S3+S4"])),
    ]
    for pipeline in ("P-EXP", "P-PCA"):
        d = dec.loc[pipeline]
        rows.append((f"Threshold-placement share of the loss, {pipeline} ({int(d.n_material)} material-loss): median / pooled",
                     f"{d.median_op_share_material:.3f} / {d.pooled_op_share_material:.3f}", ""))
    table(pd.DataFrame(rows, columns=["Summary", "Estimate", "95\\% interval"]), "s_stage4_posthoc.tex",
          "Post hoc Stage-4 summaries, computed from the stored one-shot scores as for Stage 3 (Table~\\ref{tab:s_posthoc}). "
          "$\\Delta$BA: MIX minus the fixed threshold. The hierarchical bootstrap resamples cohorts, then participants, and refits MIX in every draw "
          "(10{,}000 replicates). "
          "Improved and worsened: a change of more than 0.02. The alarm rows use the alarm statistic as a continuous score; at the "
          f"development cut-off it flagged {round(alarm.sensitivity_at_c['S4'] * 6)} of 6 material-loss Stage-4 cohorts and "
          f"{round((1 - alarm.specificity_at_c['S4']) * 9)} of the 9 others.", "tab:s_stage4_posthoc", colspec="lrl")


def decomposition_stage4() -> None:
    d = pd.read_csv(R / "decomposition.csv")
    d = d[d.pipeline == "P-EXP"].sort_values(["task", "cohort"], ascending=[False, True], kind="mergesort")
    out = pd.DataFrame({"Task": d.task.map({"psoriasis_skin": "PSO", "cd_colon": "CD"}), "Cohort": d.cohort, "AUROC": d.auroc, "BA fixed": d.ba_frozen,
                        "BA thr (LOO)": d.ba_thr_loo, "BA*": d.ba_ceiling, "Placement": d.operating_point_loss, "Ranking res.": d.ranking_residual,
                        "Material loss": d.material_loss.map({True: "yes", False: "no"})})
    table(out, "s_decomposition_s4.tex",
          "Where accuracy is lost on the 15 Stage-4 cohorts (P-EXP): the values behind the Stage-4 panel of the main-text decomposition figure, computed post hoc from the stored one-shot scores "
          "with the leave-one-participant-out diagnostics of Table~\\ref{tab:s_decomp}. Columns as in that table.", "tab:s_decomp_s4", colspec="llrrrrrrl")


def psoriasis() -> None:
    summary = pd.read_csv(R / "pso_summary.csv")
    totals = pd.read_csv(R / "pso_totals.csv").set_index(["method", "psoriasis_fit"])
    contrasts = pd.read_csv(R / "pso_contrasts.csv").set_index("contrast")
    cohorts = sorted(pd.read_csv(R / "pso_metrics.csv").cohort.unique())
    record = pd.read_csv(R / "metrics.csv")
    fixed = record[(record.method == "FIXED") & ~record.cohort.str.contains("__")].set_index("cohort")
    pso = fixed.loc[cohorts]
    rows = [{"Method": "Fixed threshold (record)", "Fitted on": "all three", "Mean BA": float(pso.balanced_accuracy.mean()), "Harms": "--",
             "One-class": int(pso.predicted_positive_fraction.isin([0.0, 1.0]).sum()), "AUROC": float(pso.auroc.mean()),
             "BA (15)": float(fixed.balanced_accuracy.mean()), "Harms (15)": "--"}]
    names = {"RANK_FIXED": "Rank, fixed threshold", "RANK_MIX": "Rank, MIX on the rank scores", "ZCR": "ZCR"}
    for method, label in names.items():
        for fit, studies in (("all studies", "all three"), ("without GSE13355", "two studies")):
            r = summary[(summary.method == method) & (summary.fit == fit)].iloc[0]
            t = totals.loc[(method, fit)]
            rows.append({"Method": label, "Fitted on": studies, "Mean BA": float(r.mean_ba), "Harms": f"{int(r.n_harm_gt_0_05)}/{int(r.n_nonmaterial)}",
                         "One-class": int(r.n_one_class), "AUROC": float(r.mean_auroc), "BA (15)": float(t.mean_ba), "Harms (15)": t.harms})

    def contrast(key: str) -> str:
        c = contrasts.loc[key]
        sign = "$+$" if c.mean_ba_difference >= 0 else "$-$"
        fmt = lambda v: ("$-$" if v < 0 else "") + f"{abs(v):.3f}"  # noqa: E731
        return f"{sign}{abs(c.mean_ba_difference):.3f} [{fmt(c.lower)}, {fmt(c.upper)}]"

    table(pd.DataFrame(rows), "s_pso_without.tex",
          "Post hoc: the psoriasis rank-normalisation and ZCR models fitted on all three development studies, or on the two that remain without GSE13355 "
          f"(deposited as residuals), on the {len(cohorts)} psoriasis Stage-4 cohorts. Mean BA, harms, one-class and mean AUROC refer to these cohorts. "
          "Harms: non-material psoriasis cohorts losing more than 0.05 BA against the record's fixed threshold. "
          "One-class: cohorts assigned entirely to one class. BA (15) and Harms (15): the Stage-4 totals over all 15 cohorts, with the Crohn's cohorts as before. "
          "Mean BA difference, without minus with the study, with a cohort-resampling 95\\% interval (10{,}000 replicates): "
          f"rank normalisation {contrast('RANK_FIXED: without - all studies')}; MIX on the rank scores {contrast('RANK_MIX: without - all studies')}; "
          f"ZCR {contrast('ZCR: without - all studies')}. Rank normalisation without the study against the record's fixed threshold: "
          f"{contrast('RANK_FIXED without - fixed threshold (record)')}. The primary model was not refitted.",
          "tab:s_pso_without", colspec="llrrrrrr")


def main() -> int:
    stage4_posthoc()
    decomposition_stage4()
    psoriasis()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
