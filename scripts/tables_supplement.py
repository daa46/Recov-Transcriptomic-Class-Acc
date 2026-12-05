#!/usr/bin/env python3
"""Tables S1, S2, S5-S8 and S10-S12: data sources, where accuracy is lost, Stage 1-2 results, and the per-cohort
results and decision quantities of Stages 3 and 4 (outputs/tables/)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "tables"
R = ROOT / "results"
BOUNDARY = ("GSE66407 lies exactly on the 0.10 material-loss boundary; the erratum in Section~\\ref{sec:stage3} gives the exact-rule recount, under which every decision is unchanged.")


def fmt(v, d=3):
    if isinstance(v, (float, np.floating)):
        return "--" if not np.isfinite(v) else f"{v:.{d}f}"
    text = str(v)
    if "\\" in text or "$" in text:  # already LaTeX
        return text
    return text.replace("_", "\\_").replace("%", "\\%").replace("&", "\\&")


def table(df: pd.DataFrame, path: str, caption: str, label: str, colspec: str | None = None, digits: int = 3, sep: str = "4pt") -> None:
    """AAAI-27 tables: 9 pt (\\small), caption under the table, no line-spacing change; only \\tabcolsep is adjusted."""
    cols = list(df.columns)
    spec = colspec or ("l" * 1 + "r" * (len(cols) - 1))
    lines = [f"\\begin{{table*}}[!ht]\\centering\\small\\setlength{{\\tabcolsep}}{{{sep}}}",
             f"\\begin{{tabular}}{{@{{}}{spec}@{{}}}}", "\\toprule", " & ".join(fmt(c) for c in cols) + " \\\\", "\\midrule"]
    for _, row in df.iterrows():
        lines.append(" & ".join(fmt(v, digits) for v in row.tolist()) + " \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", f"\\caption{{{caption}}}\\label{{{label}}}", "\\end{table*}", ""]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / path).write_text("\n".join(lines))


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    tasks = {"ra_synovium": "RA", "ad_skin": "AD", "active_uc_colon": "UC"}

    # S1: data sources (participants per class) for all 36 sources
    dev = pd.read_csv(R / "development/development_logits.csv")
    dev = dev[(dev.base_model == "pooled_class_balanced_erm") & (dev.representation == "expression")]
    rows = [{"Stage": "D", "Task": tasks[t], "Accession": s, "Cases": int(g.label.sum()), "Controls": int((1 - g.label).sum())}
            for (t, s), g in dev.groupby(["task", "held_source"])]
    frozen = pd.read_csv(R / "development/stage1_logits.csv")
    s2 = pd.read_csv(R / "development/stage2_logits.csv")
    ext = pd.concat([frozen.assign(stage="E (Stage 1)"), s2[s2.analysis_stage == "stage2_fresh"].assign(stage="E (Stage 2)")])
    ext = ext[(ext.base_model == "pooled_class_balanced_erm") & (ext.representation == "expression")]
    rows += [{"Stage": st, "Task": tasks[t], "Accession": s, "Cases": int(g.label.sum()), "Controls": int((1 - g.label).sum())}
             for (st, t, s), g in ext.groupby(["stage", "task", "study_id"])]
    ledger = pd.read_csv(R / "stage3/preparation_ledger.csv")
    for r in ledger.itertuples():
        rows.append({"Stage": "Stage 3" if r.status == "prepared" else "Stage 3 (excluded)", "Task": tasks[r.task], "Accession": r.accession,
                     "Cases": int(r.n_case_participants), "Controls": int(r.n_control_participants)})
    src = pd.DataFrame(rows)
    plat = ledger.set_index("accession")[["platform", "assay", "frozen_feature_coverage", "flags", "reason", "status"]]
    # Platform and gene-list coverage of the development and Stage 1-2 studies
    early_platform = pd.concat([pd.read_csv(R / "development/development_preprocessing.csv").set_index("study_accession").platform,
                                pd.read_csv(R / "development/stage1_preprocessing.csv").set_index("study_accession").platform,
                                pd.read_csv(R / "development/stage2_preprocessing.csv").set_index("study_id").platform])
    early_coverage = pd.read_csv(R / "development/gene_coverage.csv").set_index("accession").coverage
    src["Platform"] = src.Accession.map(plat.platform).fillna(src.Accession.map(early_platform)).fillna("")
    src["Coverage"] = src.Accession.map(plat.frozen_feature_coverage).fillna(src.Accession.map(early_coverage))
    short = {"repeated_biopsies_per_participant": "repeat biopsies", "non_count_normalisation": "non-count", "paediatric": "paediatric",
             "surgical_controls": "surgical controls", "surgical_full_thickness_tissue": "surgical tissue", "custom_cdf_ensembl": "custom CDF",
             "both_classes_at_minimum_5": "5/5 minimum", "controls_at_minimum_5": "5 controls", "s3_9_reprocessed_from_fe_files": "re-processed",
             "acquisition_batch_confounded_with_class": "scan batch = class", "same_lab_as_development": "dev.\\ lab",
             "within_series_restriction_paediatric_only": "paediatric rows only", "s3_9_checked_unbaselined": "un-baselined",
             "shared_investigator_with_development": "dev.\\ investigator", "submitter_gene_filter": "gene-filtered deposit",
             "half_integer_counts": "half-integer counts", "controls_elderly_only": "elderly controls", "ffpe_ampliseq": "FFPE AmpliSeq",
             "deposited_log_cpm_value_type_user_decision": "log-CPM deposit"}
    def notes(a):
        if a not in plat.index:
            return ""
        f = plat.loc[a, "flags"]
        text = ", ".join(short.get(x, x) for x in str(f).split(";")) if isinstance(f, str) else ""
        reason = plat.loc[a, "reason"]
        if isinstance(reason, str):
            extra = ("excluded: coverage < 0.80" if plat.loc[a, "status"] != "prepared"
                     else "initially excluded by a mis-specified overlap check; corrected before scoring (Section~\\ref{sec:status})")
            text = (text + "; " if text else "") + extra
        return text
    src["Notes"] = [notes(a) for a in src.Accession]
    table(src, "s_sources.tex", "All 38 data sources (participants per class). D: development leave-one-study-out boundaries; E: external Stages 1--2; Stage 3: protocol-frozen, one-shot evaluation of retrospective cohorts. Coverage = fraction of the task's fixed gene list mapped in the study; it is 1 for the development studies by construction, because the list is the set of genes they share. Flags were recorded during blind preparation.",
          "tab:s_sources", colspec="lllrrlrp{5.4cm}", sep="3pt")

    # S2: decomposition at the 36 boundaries of D, E and Stage 3 (P-EXP); Stage 4 is in s_decomposition_s4.tex
    d = pd.read_csv(R / "development/decomposition.csv")
    d = d[d.representation == "expression"][["boundary_set", "study_id", "auroc", "ba_frozen", "ba_thr_loo", "ba_ceiling", "operating_point_loss", "ranking_residual"]]
    s3 = pd.read_csv(R / "stage3/ph1_decomposition.csv", float_precision="round_trip")
    s3 = s3[s3.pipeline == "P-EXP"].assign(boundary_set="Stage 3").rename(columns={"cohort": "study_id"})[d.columns]
    dec = pd.concat([d, s3]).rename(columns={"boundary_set": "Set", "study_id": "Boundary", "auroc": "AUROC", "ba_frozen": "BA fixed", "ba_thr_loo": "BA thr (LOO)",
                                             "ba_ceiling": "BA*", "operating_point_loss": "Placement", "ranking_residual": "Ranking res."})
    table(dec, "s_decomposition.tex", "Where accuracy is lost (P-EXP) at the 36 boundaries of D, E and Stage 3; leave-one-participant-out diagnostics. BA thr (LOO): BA with a threshold refitted on the other participants. Placement: that BA minus BA at the fixed threshold. Ranking res.: one minus that refitted BA. D: development evidence; E: post hoc; Stage 3: post hoc diagnostic of the one-shot scores (PH-1). Stage 4 is in Table~\\ref{tab:s_decomp_s4}.", "tab:s_decomp")

    # S3: native ladder on E (P-EXP) with refit-per-draw bootstrap for MIX
    n = pd.read_csv(R / "development/ladder.csv")
    b = pd.read_csv(R / "development/ladder_bootstrap.csv")
    e = n[(n.boundary_set == "E") & (n.representation == "expression")]
    piv = e.pivot_table(index="study_id", columns="method", values="balanced_accuracy")
    keep = ["FROZEN", "cal1_random_oof_platt", "cal2_source_crossfit_platt", "t3_source_crossfit_maximin", "QNT", "ZCR", "CBT", "MIX"]
    piv = piv[[k for k in keep if k in piv.columns]].rename(columns={"FROZEN": "Fixed", "cal1_random_oof_platt": "CAL-1", "cal2_source_crossfit_platt": "CAL-2", "t3_source_crossfit_maximin": "T-3"})
    bm = b[(b.boundary_set == "E") & (b.representation == "expression") & (b.method == "MIX") & (b.metric == "balanced_accuracy")].set_index("study_id")
    piv["MIX$-$fixed 95\\% CI"] = [f"[{bm.loc[s, 'diff_vs_frozen_lower']:.3f}, {bm.loc[s, 'diff_vs_frozen_upper']:.3f}]" for s in piv.index]
    table(piv.reset_index().rename(columns={"study_id": "Cohort"}), "s_native_E.tex",
          "Native-batch BA on the five external cohorts (P-EXP; post hoc to E). CAL-1 for AD was not estimable (separation). The interval refits MIX in every bootstrap draw.", "tab:s_native")

    # S6: Stage-3 per-cohort results
    m = pd.read_csv(R / "stage3/metrics.csv")
    info = pd.read_csv(R / "stage3/cohort_estimators.csv").set_index("cohort")
    boot = pd.read_csv(R / "stage3/bootstrap_mix.csv").set_index("cohort")
    wide = m.pivot_table(index="cohort", columns="method", values="balanced_accuracy")
    fr = m[m.method == "FROZEN"].set_index("cohort")
    s3t = pd.DataFrame({"Cohort": wide.index, "n": [int(info.loc[c, "n_participants"]) for c in wide.index], "AUROC": fr.auroc.loc[wide.index].values,
                        "BA*": fr.ba_ceiling.loc[wide.index].values, "Fixed": wide.FROZEN.values, "MIX": wide.MIX.values,
                        "MIX$-$fixed 95\\% CI": [f"[{boot.loc[c, 'mix_minus_frozen_ba_lower']:.3f}, {boot.loc[c, 'mix_minus_frozen_ba_upper']:.3f}]" for c in wide.index],
                        "CBT": wide.CBT.values, "QNT": wide.QNT.values, "CAL-2": wide.CAL2.values, "MIX action": [{"ok": "acted", "fallback_frozen": "abstained"}[info.loc[c, "mix_status"]] for c in wide.index],
                        "Alarm": ["yes" if info.loc[c, "alarm_primary"] else "no" for c in wide.index]})
    table(s3t, "s_stage3.tex", "Stage-3 one-shot results per cohort (frozen protocol). BA* is the in-sample best-threshold oracle. GSE193309\\_\\_baseline is the pre-specified baseline-visit sensitivity version. " + BOUNDARY, "tab:s_stage3")

    # S7: Stage-3 decision quantities for all pre-declared sets + post hoc summaries
    dec3 = json.loads((R / "stage3/decisions.json").read_text())["decisions"]
    set_names = {"primary": "Primary (all 22)", "size_ge_16": "${\\geq}16$ participants", "size_lt_16": "${<}16$ participants",
                 "without_GSE97012": "Without GSE97012", "GSE193309_baseline_only": "GSE193309, baseline visits only",
                 "one_per_related_centre": "One per related centre", "without_non_count_normalisation": "Without TPM/FPKM/RPKM",
                 "P-PCA_primary": "PCA representation"}  # reader-facing names for the protocol's set keys
    dq = pd.DataFrame([{"Set": set_names.get(k, k), "Cohorts": v["n_cohorts"], "Material-loss": len(v["material_loss"]), "Median R": v["median_R"],
                        "Harms / allowance": f"{v['n_harm_gt_0.05']}/{v['harm_allowance']}", "Confirmed": "yes" if v["confirmed"] else "no"} for k, v in dec3.items()])
    table(dq, "s_stage3_sets.tex", "Pre-specified decision quantities on the primary set and every pre-specified sensitivity set (Stage 3), as computed by the frozen code. " + BOUNDARY, "tab:s_sets")
    ph4 = json.loads((R / "stage3/ph4_recovery_summaries.json").read_text())["MIX_material"]
    ph5 = json.loads((R / "stage3/ph5_selective_repair.json").read_text())["MIX_acted_material"]
    ph2 = json.loads((R / "stage3/ph2_pooled.json").read_text())
    ph6 = json.loads((R / "stage3/ph6_cascade_hypothesis.json").read_text())
    ph3 = json.loads((R / "stage3/ph3_variant_decisions.json").read_text())
    ci = lambda x: f"[{x[0]:.3f}, {x[1]:.3f}]"
    post = pd.DataFrame([
        {"Summary": "Mean $\\Delta$BA, all 22 (hierarchical bootstrap)", "Estimate": f"{ph2['mean_delta_ba_all']:.3f}", "95\\% interval": ci(ph2["mean_delta_ba_all_95ci"])},
        {"Summary": "Mean $\\Delta$BA, 15 material-loss", "Estimate": f"{ph2['mean_delta_ba_material']:.3f}", "95\\% interval": ci(ph2["mean_delta_ba_material_95ci"])},
        {"Summary": f"Improved / unchanged / worsened (sign test p={ph2['sign_test_p_two_sided']:.4f})", "Estimate": f"{ph2['improved_gt_0.02']}/{ph2['unchanged']}/{ph2['worsened_lt_-0.02']}", "95\\% interval": ""},
        {"Summary": "Median R, material-loss (pre-specified statistic)", "Estimate": f"{ph4['median_R']:.3f}", "95\\% interval": ci(ph4["median_R_95ci"])},
        {"Summary": "Mean R, material-loss", "Estimate": f"{ph4['mean_R']:.3f}", "95\\% interval": ci(ph4["mean_R_95ci"])},
        {"Summary": "Pooled R, material-loss", "Estimate": f"{ph4['pooled_R']:.3f}", "95\\% interval": ci(ph4["pooled_R_95ci"])},
        {"Summary": "Median R where MIX acted (12/15)", "Estimate": f"{ph5['median_R']:.3f}", "95\\% interval": ci(ph5["median_R_95ci"])},
        {"Summary": "Pooled R where MIX acted", "Estimate": f"{ph5['pooled_R']:.3f}", "95\\% interval": ci(ph5["pooled_R_95ci"])},
        {"Summary": "Variant V1 / V3 median R (unselected on D)", "Estimate": f"{ph3['V1']['median_R']:.3f} / {ph3['V3']['median_R']:.3f}", "95\\% interval": ""},
        {"Summary": "Hypothesis only: MIX$\\to$CBT cascade, mean BA (22) / pooled R", "Estimate": f"{ph6['stage3_mean_ba_22']['CASCADE']:.3f} / {ph6['stage3_recovery']['pooled_R']:.3f}", "95\\% interval": ""},
    ])
    post.insert(0, "Plan", ["PH-2", "PH-2", "PH-2", "PH-2", "PH-4", "PH-4", "PH-5", "PH-5", "PH-3", "PH-6"])
    table(post, "s_stage3_posthoc.tex", "Post hoc Stage-3 summaries on the material-loss classification computed by the frozen code (15 cohorts). Their chronology is in Section~\\ref{sec:status}, and the exact-rule values are in the erratum (Section~\\ref{sec:stage3}).", "tab:s_posthoc", colspec="llrl")

    # Stage 4: new diseases
    s4task = {"psoriasis_skin": "PSO", "cd_colon": "CD"}
    dev4 = pd.read_csv(R / "stage4/development_sample_decisions.csv")
    dev_notes = {"GSE13355": "deposited batch- and sex-adjusted residuals", "GSE166925": "surgical; cancer-adjacent controls"}
    rows4 = []
    devcov = pd.read_csv(R / "stage4/development_coverage.csv").set_index("accession")
    for (task, study), g in dev4.groupby(["task", "study_id"], sort=False):
        inc = g[g.included.astype(str) == "True"]
        if not len(inc):  # excluded development candidates are described in the text
            continue
        rows4.append({"Task": s4task[task], "Role": "development", "Accession": study,
                      "Cases": inc[inc["class"] == "case"].participant_id.nunique(),
                      "Controls": inc[inc["class"] == "control"].participant_id.nunique(),
                      "Platform": devcov.platform[study], "Coverage": devcov.coverage[study], "Notes": dev_notes.get(study, "")})
    led4 = pd.read_csv(R / "stage4/preparation_ledger.csv")
    for r in led4[led4.status == "prepared"].sort_values(["task", "order"]).itertuples():
        notes = ", ".join(str(r.flags).split(";")).replace("_", " ") if isinstance(r.flags, str) else ""
        rows4.append({"Task": s4task[r.task], "Role": "test", "Accession": r.accession, "Cases": int(r.n_case_participants),
                      "Controls": int(r.n_control_participants), "Platform": r.platform, "Coverage": r.frozen_feature_coverage, "Notes": notes})
    table(pd.DataFrame(rows4), "s_stage4_sources.tex", "Stage-4 sources (participants per class): the three development studies per new disease and the 15 test cohorts. "
          "Coverage = fraction of the task's frozen gene list mapped; it is 1 for the development studies by construction. "
          "Excluded candidates are described in the text.", "tab:s_stage4_sources", colspec="lllrrlrp{5.1cm}", sep="3pt")
    O4 = R / "stage4"
    m4 = pd.read_csv(O4 / "metrics.csv")
    m4 = m4[~m4.cohort.str.contains("__")]
    info4 = pd.read_csv(O4 / "cohort_estimators.csv").set_index("cohort")
    boot4 = pd.read_csv(O4 / "bootstrap_mix.csv").set_index("cohort")
    w4 = m4.pivot_table(index="cohort", columns="method", values="balanced_accuracy")
    f4 = m4[m4.method == "FIXED"].set_index("cohort")
    order = sorted(w4.index, key=lambda c: (info4.loc[c, "task"] != "psoriasis_skin", c))
    s4t = pd.DataFrame({"Cohort": order, "Task": [s4task[info4.loc[c, "task"]] for c in order], "n": [int(info4.loc[c, "n_participants"]) for c in order],
                        "AUROC": f4.auroc.loc[order].values, "BA*": f4.ba_ceiling.loc[order].values, "Fixed": w4.FIXED.loc[order].values, "MIX": w4.MIX.loc[order].values,
                        "MIX$-$fixed 95\\% CI": [f"[{boot4.loc[c, 'mix_minus_fixed_ba_lower']:.3f}, {boot4.loc[c, 'mix_minus_fixed_ba_upper']:.3f}]" for c in order],
                        "CBT": w4.CBT.loc[order].values, "QNT": w4.QNT.loc[order].values, "CAL-2": w4.CAL2.loc[order].values,
                        "MIX action": [{"ok": "acted", "fallback_frozen": "abstained"}.get(info4.loc[c, "mix_status"], info4.loc[c, "mix_status"]) for c in order],
                        "Alarm": ["yes" if info4.loc[c, "alarm_primary"] else "no" for c in order]})
    table(s4t, "s_stage4.tex", "Stage-4 one-shot results per cohort (frozen protocol; new diseases). BA* is the in-sample best-threshold oracle; "
          "the interval refits MIX in every bootstrap draw (2,000 draws).", "tab:s_stage4")
    d4 = json.loads((O4 / "decisions.json").read_text())["decisions"]
    names = {"primary": "Primary (all 15)", "pso_only": "Psoriasis only", "cd_only": "Crohn's only", "size_ge_16": "${\\geq}16$ participants",
             "size_lt_16": "${<}16$ participants", "without_non_count_normalisation": "Without TPM/FPKM/RPKM", "one_per_related_centre": "One per related centre",
             "cd_active_or_inflamed_only": "Crohn's, active/inflamed only", "P-PCA_primary": "PCA representation"}
    dq4 = pd.DataFrame([{"Set": names.get(k, k), "Cohorts": v["n_cohorts"], "Material-loss": len(v["material_loss"]), "Median R": v["median_R"],
                         "Harms / allowance": f"{v['n_harm_gt_0.05']}/{v['harm_allowance']}", "Confirmed": "yes" if v["confirmed"] else "no"} for k, v in d4.items()])
    table(dq4, "s_stage4_sets.tex", "Pre-specified Stage-4 decision quantities on the primary set and every pre-specified sensitivity set "
          "(material loss iff BA* $-$ BA$_{\\text{fixed}} \\geq 0.10 - 10^{-9}$; harm iff BA$_{\\text{fixed}}$ $-$ BA$_{\\text{MIX}} > 0.05 + 10^{-9}$).", "tab:s_stage4_sets")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
