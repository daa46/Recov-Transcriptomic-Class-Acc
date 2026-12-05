#!/usr/bin/env python3
"""Main-text Tables 1-3 and Tables S15, S17, S18 and S24 (outputs/tables/):
  main_table_rule.tex      Table 1, the pre-specified decision rule in each evaluation
  main_table_methods.tex   Table 2, all comparators
  main_table_heldout.tex   Table 3, held-out evaluation with 16 unlabelled reference participants
  s_stage5_details.tex, s_stage5_eligibility.tex, s_comparators34.tex, s_heldout_cohorts.tex
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "tables"
R = ROOT / "results"
DAGGER = r"$^{\dagger}$"


def load_json(path: Path) -> dict:
    return json.loads(path.read_text())


def write(name: str, text: str) -> Path:
    path = OUT / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


# --- Table 1: the decision rule -------------------------------------------------

def linear_rule_row(stage: int) -> dict:
    decision = load_json(R / f"stage{stage}/decisions.json")["decisions"]["primary"]
    estimators = pd.read_csv(R / f"stage{stage}/cohort_estimators.csv")
    harms = decision.get("n_harm_gt_0.05", sum(v < -0.05 for v in decision["harm_by_cohort"].values()))
    return dict(cohorts=decision["n_cohorts"], material=len(decision["material_loss"]), median_R=decision["median_R"],
                harms=harms, allowance=decision["harm_allowance"], kept=int((estimators.mix_status != "ok").sum()),
                met=decision["confirmed"])


def tabpfn_rule_row(stage: int) -> dict:
    s = load_json(R / "tabpfn/summary.json")["stages"][str(stage)]
    mix = s["TPF_MIX"]
    return dict(cohorts=s["cohorts"], material=s["TPF_n_material"], median_R=mix["median_R_material"],
                harms=mix["n_harms"], allowance=mix["harm_allowance"], kept=len(mix["abstained_or_failed"]),
                met=mix["original_rule_met_descriptive"])


def stage5_rule_row(summary: Path) -> dict:
    s = load_json(summary)
    mix = s["decision_rule"]["MIX"]
    return dict(cohorts=s["cohorts"], material=len(mix["material_cohorts"]), median_R=mix["median_R"],
                harms=mix["n_harms"], allowance=mix["harm_allowance"], kept=len(mix["abstained_or_failed"]),
                met=mix["confirmed"])


def table_rule() -> Path:
    rows = [(3, "Linear", linear_rule_row(3)), (4, "Linear", linear_rule_row(4)),
            (5, "Linear", stage5_rule_row(R / "stage5/linear_summary.json")),
            (3, "TabPFN", tabpfn_rule_row(3)), (4, "TabPFN", tabpfn_rule_row(4)),
            (5, "TabPFN", stage5_rule_row(R / "stage5/tabpfn_summary.json"))]
    body = []
    for i, (stage, model, r) in enumerate(rows):
        mark = DAGGER if model == "TabPFN" else ""
        end = r" \\\midrule" if i == 2 else r" \\"
        body.append(f"{stage} ({r['cohorts']}){mark} & {model} & {r['material']} & {r['median_R']:.3f} & "
                    f"{r['harms']} / {r['allowance']} & {r['kept']} & {'Yes' if r['met'] else 'No'}{end}")
    text = "\n".join([
        r"\begin{table}[!tb]\centering\small\setlength{\tabcolsep}{3pt}",
        r"\begin{tabular}{@{}llrrrrc@{}}\toprule",
        r"Stage & Model & Material & Median $R$ & Harms & Kept & Met \\\midrule",
        *body,
        r"\bottomrule\end{tabular}",
        r"\caption{Pre-specified decision rule for three linear evaluations (Stage~3, new cohorts; Stage~4, new diseases; "
        r"Stage~5, new tissue; cohort counts in brackets). Material denotes cohorts with fixed-threshold BA at least 0.10 "
        r"below the best threshold; median $R$ is the fraction of that gap recovered by MIX. Harms: non-material cohorts "
        r"losing more than 0.05 BA / allowance. Kept indicates original thresholds retained. Success requires median "
        r"$R\geq0.5$ and harms within allowance; Stage~3 uses frozen-code classification (Methods). $^{\dagger}$Additional "
        r"TabPFN analysis using the same rule. Stage-5 details are in the supplement.}",
        r"\label{tab:rule}",
        r"\end{table}", ""])
    return write("main_table_rule.tex", text)


# --- Stage 5 details and eligibility --------------------------------------------

def stage5_details() -> Path:
    lin, tpf = load_json(R / "stage5/linear_summary.json"), load_json(R / "stage5/tabpfn_summary.json")
    lin_p = pd.read_csv(R / "stage5/linear_paired_results.csv").set_index(["arm_a", "arm_b"])
    tpf_p = pd.read_csv(R / "stage5/tabpfn_paired_results.csv").set_index(["arm_a", "arm_b"])
    tpf_m = pd.read_csv(R / "stage5/tabpfn_cohort_metrics.csv").groupby("arm")[["brier50", "nll50"]].mean()
    ledger = pd.read_csv(R / "stage5/preparation_ledger.csv")
    prepared = ledger[ledger.status == "prepared"]
    sizes = sorted((prepared.n_case_participants + prepared.n_control_participants).tolist())

    def rule(s):
        r = s["decision_rule"]
        return r["MIX"], r["BG14"]

    def met(x):
        return "Met" if x else "Not met"

    (lm, lb), (tm, tb) = rule(lin), rule(tpf)
    low_auroc = sorted(v for v in lin["auroc_by_cohort"].values() if v < 0.8)
    rows = [
        ("Material-loss cohorts", f"{len(lm['material_cohorts'])} / {lin['cohorts']}", f"{len(tm['material_cohorts'])} / {tpf['cohorts']}"),
        ("Median $R$, MIX / BG14", f"{lm['median_R']:.2f} / {lb['median_R']:.2f}", f"{tm['median_R']:.2f} / {tb['median_R']:.2f}"),
        (r"$R\geq0.50$ criterion, MIX / BG14", f"{met(lm['confirmed'])} / {met(lb['confirmed']).lower()}",
         f"{met(tm['confirmed'])} / {met(tb['confirmed']).lower()}"),
        ("MIX abstentions", f"{len(lm['abstained_or_failed'])} / {lin['cohorts']}", f"{len(tm['abstained_or_failed'])} / {tpf['cohorts']}"),
        ("Any BA decrease, MIX / BG14", f"{len(lm['losses_any'])} / {len(lb['losses_any'])}", f"{len(tm['losses_any'])} / {len(tb['losses_any'])}"),
        ("Exact $p$, MIX versus fixed", f"{lin_p.loc[('MIX', 'FIXED'), 'sign_flip_p']:.5f}", f"{tpf_p.loc[('MIX', 'FIXED'), 'sign_flip_p']:.5f}"),
        ("Exact $p$, BG14 versus fixed", f"{lin_p.loc[('BG14', 'FIXED'), 'sign_flip_p']:.5f}", f"{tpf_p.loc[('BG14', 'FIXED'), 'sign_flip_p']:.5f}"),
        ("Median threshold-placement share", f"{lin['threshold_placement_share_material']['median']:.2f}",
         f"{tpf['threshold_placement_share_material']['median']:.2f}"),
    ]

    def interval(row):
        lo = f"{row.lower:.3f}"
        lo = f"${lo}$" if lo.startswith("-") else lo
        return f"{row.difference:+.3f} [{lo}, {row.upper:.3f}]"

    caption = (
        r"\caption{Stage-5 decision details for both model types (main-text Table~1 gives the decision rule for all "
        r"frozen stages). Cohorts, not participants, are the units of analysis; exact two-sided sign-flip tests are "
        f"unadjusted. Linear AUROC is {low_auroc[0]:.2f} and {low_auroc[1]:.2f} in two cohorts, where part of the loss is "
        r"ranking rather than threshold placement. BG14 minus MIX is "
        f"{interval(lin_p.loc[('BG14', 'MIX')])} (linear) and {interval(tpf_p.loc[('BG14', 'MIX')])} (TabPFN). With TabPFN, "
        r"BG14 improves decisions but not equal-class Brier/log loss ("
        f"{tpf_m.loc['FIXED', 'brier50']:.3f}/{tpf_m.loc['FIXED', 'nll50']:.3f} fixed; "
        f"{tpf_m.loc['BG14', 'brier50']:.3f}/{tpf_m.loc['BG14', 'nll50']:.3f} BG14). Cohort details (control types, tissue "
        r"state, formalin-fixed archival tissue, submission batches and the two small cohorts, "
        f"$n={sizes[0]}$ and {sizes[1]}) are given in this section. " r"$^{\dagger}$Additional analysis.}")
    text = "\n".join([
        r"\begin{table}[!ht]\centering\small\setlength{\tabcolsep}{3pt}",
        r"\begin{tabular}{@{}lrr@{}}\toprule",
        f"Stage 5, {lin['cohorts']} cohorts / {lin['participants']} people & Linear & TabPFN{DAGGER} " r"\\\midrule",
        *[f"{a} & {b} & {c} " r"\\" for a, b, c in rows],
        r"\bottomrule\end{tabular}",
        caption,
        r"\label{tab:s_stage5_details}",
        r"\end{table}", ""])
    return write("s_stage5_details.tex", text)


def stage5_eligibility() -> Path:
    ledger = pd.read_csv(R / "stage5/preparation_ledger.csv")
    lin = load_json(R / "stage5/linear_summary.json")["auroc_by_cohort"]
    tpf = load_json(R / "stage5/tabpfn_summary.json")
    shares = (load_json(R / "stage5/linear_summary.json")["threshold_placement_share_material"]["median"],
              tpf["threshold_placement_share_material"]["median"])
    rows = []
    for r in ledger.itertuples():
        auroc = (f"{lin[r.accession]:.3f} / {tpf['auroc_by_cohort'][r.accession]:.3f}"
                 if r.accession in lin else "--")
        flags = "; ".join(f.replace("_", " ") for f in str(r.flags).split(";"))
        rows.append(f"{r.accession} & {r.n_case_participants} & {r.n_control_participants} & {auroc} & {flags}" r"\\")
    excluded = ledger[ledger.status != "prepared"].iloc[0]
    caption = (
        f"\\caption{{All {len(ledger)} Stage-5 eligibility decisions. {excluded.accession} was excluded for gene coverage "
        f"{excluded.frozen_feature_coverage:.3f}, below the 0.80 minimum, and was not scored. GSE215924: the original "
        r"publication describes uninflamed tissue, and its activity-unknown flag is kept. Among material-loss cohorts, "
        f"threshold placement accounts for a median {shares[0]:.2f} of the lost BA with the linear model and "
        f"{shares[1]:.2f} with TabPFN; the rest comes from overlapping case and control scores.}}")
    words = {7: "seven"}
    caption = caption.replace(f"All {len(ledger)} ", f"All {words.get(len(ledger), len(ledger))} ")
    text = "\n".join([
        r"\begin{table}[!htbp]\centering\small",
        r"\begin{tabular}{@{}lrrlp{6.5cm}@{}}\toprule",
        r"Stage-5 cohort & CD & Control & AUROC linear / TabPFN & Recorded applicability concerns \\\midrule",
        *rows,
        r"\bottomrule\end{tabular}",
        caption,
        r"\label{tab:s_stage5_eligibility}",
        r"\end{table}", ""])
    return write("s_stage5_eligibility.tex", text)


# --- Table 3 and the held-out cohorts ------------------------------------------

def table_heldout() -> Path:
    paired = pd.read_csv(R / "heldout/paired.csv")
    panel = paired[paired.panel == "all18"].set_index(["arm_a", "arm_b"])
    cohorts = pd.read_csv(R / "heldout/cohorts.csv")
    by_stage = cohorts.groupby("stage").cohort.nunique()
    repeats = int(cohorts.repeats.max())

    def mean(family, arm):
        return panel.loc[(f"{family}_{arm}", f"{family}_FROZEN"), "mean_a"]

    def gain(family, arm):
        r = panel.loc[(f"{family}_{arm}", f"{family}_FROZEN")]
        return f"{r.difference:+.3f} [{r.lower:.3f}, {r.upper:.3f}]"

    rows = []
    for family, name in [("PEXP", "Linear"), ("TPF", "TabPFN")]:
        fixed = panel.loc[(f"{family}_MIX", f"{family}_FROZEN"), "mean_b"]
        rows.append(f"{name} & {fixed:.3f} & {mean(family, 'MIX'):.3f} & {mean(family, 'BG14'):.3f} " r"\\")
    gains = [f"{name}, {arm} & " r"\multicolumn{3}{r}{" f"{gain(family, arm)}" r"} \\"
             for family, name in [("PEXP", "Linear"), ("TPF", "TabPFN")] for arm in ("MIX", "BG14")]
    words = {4: "four"}
    caption = (
        r"\caption{Held-out evaluation: thresholds fitted on 16 unlabelled reference participants and applied to the rest "
        f"of the cohort ({by_stage[3]} Stage-3 and {words.get(by_stage[4], by_stage[4])} Stage-4 cohorts, {repeats} splits per "
        r"cohort; identical evaluation participants for both models). Repeats are averaged within cohort before paired "
        r"cohort resampling. Unlike Fig.~\ref{fig:biological_recovery}, fitting and evaluation use different participants. "
        r"$^{\dagger}$Additional analysis.}")
    text = "\n".join([
        r"\begin{table}[!tb]\centering\small\setlength{\tabcolsep}{3pt}",
        r"\begin{tabular}{@{}lrrr@{}}\toprule",
        f"{by_stage.sum()}-cohort held-out BA{DAGGER} & Fixed & MIX & BG14 " r"\\\midrule",
        *rows,
        r"\midrule",
        r"\multicolumn{4}{l}{Gain versus fixed [95\% cohort interval]} \\",
        *gains,
        r"\bottomrule\end{tabular}",
        caption,
        r"\label{tab:integrated_reference}",
        r"\end{table}"])
    return write("main_table_heldout.tex", text + "\n")


def cohort_sizes() -> pd.Series:
    sizes = []
    for stage, fixed in [(3, "FROZEN"), (4, "FIXED")]:
        m = pd.read_csv(R / f"stage{stage}/metrics.csv")
        sizes.append(m[m.method == fixed].set_index("cohort").n)
    return pd.concat(sizes)


def heldout_cohorts() -> Path:
    c = pd.read_csv(R / "heldout/bg14_cohorts.csv")
    c = c[c.reference_n == 16]
    ba = c.pivot(index="cohort", columns="method", values="ba").sort_index()
    mix = c[c.method == "MIX"].set_index("cohort")
    loo = pd.read_csv(R / "heldout/leave_one_cohort_out.csv").set_index("omitted_cohort")
    deletion = pd.read_csv(R / "heldout/bg14_leave_one_out.csv")
    # Stored as MIX minus BG14; the caption reports BG14 minus MIX.
    deletion = -deletion[(deletion.method_a == "MIX") & (deletion.method_b == "BG14")].difference
    splits = pd.read_csv(R / "heldout/bg14_splits.csv.gz", usecols=["reference_n", "cohort", "repeat"])
    repeats = splits[splits.reference_n == 16].groupby("cohort")["repeat"].nunique()
    assert repeats.nunique() == 1, "cohorts differ in their number of splits"
    sizes = cohort_sizes()
    rows = []
    for cohort, r in ba.iterrows():
        g = loo.loc[cohort]
        rows.append(f"{cohort} & {sizes[cohort]} & {r.FROZEN:.3f} & {r.MIX:.3f} & {r.BG14:.3f} & {r.TIED_GATE:.3f} & "
                    f"{r.HET_NO_GATE:.3f} & {r.HET_MID:.3f} & {100 * mix.loc[cohort, 'harm']:.1f} & "
                    f"{100 * mix.loc[cohort, 'abstained']:.1f} & {g.gain:+.3f} [{g.ci_lower:.3f}, {g.ci_upper:.3f}] " r"\\")
    advantage = ba.BG14 - ba.MIX

    def signed(x):
        return f"${x:+.3f}$".replace("$-", "$-") if x < 0 else f"$+{x:.3f}$"

    caption = (
        f"\\caption{{The {len(ba)} cohorts of the primary held-out comparison (16 unlabelled reference participants; each row "
        f"averages the same {repeats.iloc[0]} recorded splits). "
        r"Tied gate, no gate and midpoint are the BG14/MIX ablations. Harm\% and Abstain\% are for MIX: harm is a loss "
        r"above 0.05 BA on an evaluable split, not the original non-material endpoint. The last column deletes that "
        f"cohort, averages the other {len(ba) - 1} and resamples cohorts 10{{,}}000 times (exploratory, pointwise). BG14 "
        f"minus MIX ranges from {signed(advantage.min())} to {signed(advantage.max())}; its positive mean survives every "
        f"single-cohort deletion ({deletion.min():.3f}--{deletion.max():.3f}). Cohorts, not splits, are the units for "
        r"paired uncertainty.}")
    text = "\n".join([
        r"\begin{table*}[!htbp]\centering\small\setlength{\tabcolsep}{3.5pt}",
        r"\begin{tabular}{@{}lrrrrrrrrrl@{}}",
        r"\toprule",
        r"Cohort & $n$ & Fixed & MIX & BG14 & Tied gate & No gate & Midpoint & Harm\% & Abstain\% & MIX gain if omitted [95\% CI] \\",
        r"\midrule",
        *rows,
        r"\bottomrule",
        r"\end{tabular}",
        caption,
        r"\label{tab:s_published_cohorts}\label{tab:s_final_cohort_robustness}",
        r"\end{table*}", ""])
    return write("s_heldout_cohorts.tex", text)


# --- Table 2: comparators -------------------------------------------------------

HARM_LOSS, TOLERANCE = 0.05, 1e-9


def summarise(ba: pd.Series, fixed: pd.Series, best: pd.Series, material: pd.Series) -> dict:
    """Mean BA; pooled recovery on material-loss cohorts; harms on the others (loss above 0.05)."""
    pooled = (ba - fixed)[material].sum() / (best - fixed)[material].sum()
    harms = int(((fixed - ba)[~material] > HARM_LOSS + TOLERANCE).sum())
    return dict(ba=ba.mean(), R=pooled, harms=harms, nonmaterial=int((~material).sum()))


def external_rows() -> dict:
    ladder = pd.read_csv(R / "development/ladder.csv")
    e = ladder[(ladder.boundary_set == "E") & (ladder.representation == "expression")]
    base = e[e.method == "FROZEN"].set_index("study_id")
    fixed, best, material = base.ba_frozen, base.ba_ceiling, base.material_loss.astype(bool)
    rows = {"FIXED": dict(ba=fixed.mean())}
    for key, method in [("CAL2", "cal2_source_crossfit_platt"), ("QNT", "QNT"), ("ZCR", "ZCR"), ("CBT", "CBT"), ("MIX", "MIX")]:
        rows[key] = summarise(e[e.method == method].set_index("study_id").balanced_accuracy.reindex(fixed.index),
                              fixed, best, material)
    rank = pd.read_csv(R / "development/rank_metrics.csv")
    rank = rank[(rank.boundary_set == "E") & (rank.pipeline == "P-RANK")].set_index("study_id").balanced_accuracy
    rows["RANK"] = summarise(rank.reindex(fixed.index), fixed, best, material)
    fill = load_json(R / "development/bg14_summary.json")["E"]["bg14"]
    rows["BG14"] = dict(ba=fill["ba"], R=fill["pooled_R"], harms=fill["harms"], nonmaterial=int((~material).sum()))
    em = pd.read_csv(R / "development/em_summary.csv").set_index(["boundary_set", "method"]).loc[("E", "EM")]
    rows["EM"] = dict(ba=em.mean_ba, R=em.pooled_R, harms=int(em.harms_gt_0_05), nonmaterial=int(em.nonmaterial))
    return rows


def record_rows(stage: int) -> dict:
    """The frozen Stage 3 or 4 record: per-cohort BA, with the record's material-loss classification."""
    metrics = pd.read_csv(R / f"stage{stage}/metrics.csv")
    decision = load_json(R / f"stage{stage}/decisions.json")["decisions"]["primary"]
    fixed_name = "FROZEN" if stage == 3 else "FIXED"
    primary = decision["material_loss"] + decision["nonmaterial"]  # excludes the sensitivity-set variants
    base = metrics[metrics.method == fixed_name].set_index("cohort").loc[primary]
    fixed, best = base.balanced_accuracy, base.ba_ceiling
    material = pd.Series(fixed.index.isin(decision["material_loss"]), index=fixed.index)
    rows = {"FIXED": dict(ba=fixed.mean())}
    for key in ("CAL2", "QNT", "CBT", "MIX"):
        ba = metrics[metrics.method == key].set_index("cohort").balanced_accuracy.reindex(fixed.index)
        rows[key] = summarise(ba, fixed, best, material)
    nonmaterial = int((~material).sum())
    fill = load_json(R / "development/bg14_summary.json")["table2_bg14"][f"stage{stage}"]
    rows["BG14"] = dict(ba=fill["ba"], R=fill["pooled_R"], harms=fill["harms"], nonmaterial=fill["nonmaterial"])
    t2 = pd.read_csv(R / "comparators/method_rows.csv").set_index(["method", "set"])
    zcr = t2.loc[("ZCR", f"Stage {stage}")]
    rows["ZCR"] = dict(ba=zcr.mean_ba, R=zcr.pooled_R, harms=int(str(zcr.harms_exact_rule).split("/")[0]), nonmaterial=nonmaterial)
    if stage == 3:
        em = pd.read_csv(R / "development/em_summary.csv").set_index(["boundary_set", "method"]).loc[("S3", "EM")]
        rows["EM"] = dict(ba=em.mean_ba, R=em.pooled_R, harms=int(em.harms_gt_0_05), nonmaterial=int(em.nonmaterial))
    else:
        em = t2.loc[("EM", "Stage 4")]
        rows["EM"] = dict(ba=em.mean_ba, R=em.pooled_R, harms=int(str(em.harms_exact_rule).split("/")[0]), nonmaterial=nonmaterial)
    rank = pd.read_csv(R / "comparators/rank_summary.csv").set_index(["stage", "method"]).loc[(f"stage{stage}", "RANK_FIXED")]
    rows["RANK"] = dict(ba=rank.mean_ba, R=rank.pooled_R, harms=int(rank.n_harm_gt_0_05), nonmaterial=int(rank.n_nonmaterial))
    return rows


def stage5_rows() -> dict:
    s = pd.read_csv(R / "stage5/comparators_summary.csv").set_index("method")
    rows = {}
    for key, method in [("FIXED", "FIXED"), ("CAL2", "CAL2"), ("QNT", "QNT"), ("ZCR", "ZCR"), ("CBT", "CBT"),
                        ("MIX", "MIX"), ("BG14", "BG14"), ("EM", "EM"), ("RANK", "RANK_FIXED")]:
        r = s.loc[method]
        rows[key] = dict(ba=r.mean_ba) if key == "FIXED" else dict(
            ba=r.mean_ba, R=r.pooled_R, harms=int(r.n_harm_gt_0_05), nonmaterial=int(r.n_nonmaterial))
    return rows


def table_methods() -> Path:
    sets = [external_rows(), record_rows(3), record_rows(4), stage5_rows()]

    def ba(x):
        return f"{x:.3f}".lstrip("0")

    def recovery(x):
        text = f"{x:.2f}".replace("0.", ".", 1)
        return f"$-${text[1:]}" if text.startswith("-") else text

    names = [("FIXED", "Fixed"), ("CAL2", r"Dev.\ Platt"), ("QNT", "QNT"), ("ZCR", f"ZCR{DAGGER}"),
             ("CBT", "ComBat (ref.)"), ("MIX", "MIX (primary)"), ("BG14", f"BG14{DAGGER}"),
             ("EM", f"EM prior adj.{DAGGER}"), ("RANK", f"Rank norm.{DAGGER}")]
    lines = []
    for key, name in names:
        if key == "FIXED":  # no recovery or harm for the reference itself
            lines.append(f"{name} & " + " & ".join(f"{ba(rows[key]['ba'])} & &" for rows in sets) + r" \\")
            continue
        cells = []
        for rows in sets:
            r = rows[key]
            cells += [ba(r["ba"]), recovery(r["R"]), f"{r['harms']}/{r['nonmaterial']}"]
        lines.append(f"{name} & " + " & ".join(cells) + r" \\")
        if key == "BG14":
            lines.append(r"\midrule")
    text = "\n".join([
        r"\begin{table*}[!t]",
        r"\centering\small\setlength{\tabcolsep}{4pt}",
        r"\begin{tabular}{@{}lccc@{\hspace{10pt}}ccc@{\hspace{10pt}}ccc@{\hspace{10pt}}ccc@{}}",
        r"\toprule",
        r" & \multicolumn{3}{c}{Stages 1--2 (5)$^{\dagger}$} & \multicolumn{3}{c}{Stage 3 (22)} & "
        r"\multicolumn{3}{c}{Stage 4 (15)} & \multicolumn{3}{c}{Stage 5 (6)$^{\dagger}$} \\",
        r"\cmidrule(r){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}\cmidrule(l){11-13}",
        r"Method & BA & $R_{\rm pool}$ & harm & BA & $R_{\rm pool}$ & harm & BA & $R_{\rm pool}$ & harm & BA & "
        r"$R_{\rm pool}$ & harm \\",
        r"\midrule",
        *lines,
        r"\bottomrule",
        r"\end{tabular}",
        r"\caption{Mean BA, pooled recovery ($\sum$gain/$\sum$recoverable on material-loss cohorts) and harms (>0.05 BA "
        r"loss on non-material cohorts) relative to the fixed threshold. Stages~1--2 are five earlier external cohorts. "
        r"$^{\dagger}$Additional analyses except Stage-5 MIX and BG14, which were pre-specified; Stage-3 pooled recovery is "
        r"also additional. Development Platt uses leave-one-study-out predictions, rank normalisation uses threshold zero, "
        r"and BG14 is the equal-variance rule of \citet{brummer2014generative}.}",
        r"\label{tab:methods}",
        r"\end{table*}", ""])
    return write("main_table_methods.tex", text)


# --- Stage 3-4 comparators (supplement) ----------------------------------------

def comparators34() -> Path:
    rank = pd.read_csv(R / "comparators/rank_summary.csv").set_index(["stage", "method"])
    zcr = pd.read_csv(R / "comparators/zcr_summary.csv").set_index(["stage", "method"])
    em = pd.read_csv(R / "comparators/em_stage4_summary.csv").set_index(["stage", "method"])
    t2 = pd.read_csv(R / "comparators/method_rows.csv").set_index(["method", "set"])
    boot = pd.concat([pd.read_csv(R / "comparators/zcr_bootstrap.csv"),
                      pd.read_csv(R / "comparators/rank_bootstrap.csv")]).set_index(["stage", "contrast"])

    def num(x, sign=False):
        text = f"{x:+.3f}" if sign else f"{x:.3f}"
        if text.startswith("-"):
            return "$-$" + text[1:]
        return "$+$" + text[1:] if text.startswith("+") else text

    def row(stage, label, r, harms=None):
        if pd.isna(r.pooled_R):
            recovery, harm = "--", "--"
        else:
            recovery = num(r.pooled_R)
            harm = harms if harms is not None else f"{int(r.n_harm_gt_0_05)}/{int(r.n_nonmaterial)}"
        return (f"{stage} & {label} & {int(r.n_cohorts)} & {r.mean_ba:.3f} & {recovery} & {harm} & "
                f"{int(r.n_one_class)} & {r.mean_auroc:.3f} " r"\\")

    zcr3 = t2.loc[("ZCR", "Stage 3")]
    rows = []
    for stage, key in [(3, "stage3"), (4, "stage4")]:
        rows += [row(stage, "Fixed threshold (record)", rank.loc[(key, "EXP_FIXED")]),
                 row(stage, "MIX (record)", rank.loc[(key, "EXP_MIX")]),
                 row(stage, "CBT (record)", rank.loc[(key, "EXP_CBT")]),
                 row(stage, "ZCR", zcr.loc[(key, "ZCR")], zcr3.harms_exact_rule if stage == 3 else None)]
        if stage == 4:
            rows += [row(4, r"EM prior adjustment, $\pi_s=0.5$", em.loc[(key, "EM")]),
                     row(4, r"EM prior adjustment, $\pi_s=\pi_{\text{train}}$", em.loc[(key, "EM_train")])]
        rows += [row(stage, "Rank, fixed threshold", rank.loc[(key, "RANK_FIXED")]),
                 row(stage, "Rank, MIX on the rank scores", rank.loc[(key, "RANK_MIX")])]
        if stage == 3:
            rows.append(r"\midrule")

    def brier(method):
        return "/".join(f"{rank.loc[(s, method), 'mean_brier_50']:.3f}" for s in ("stage3", "stage4"))

    def contrast(stage, key, label):
        b = boot.loc[(f"stage{stage}", key)]
        return f"{label} {num(b.mean_ba_difference, sign=True)} [{num(b.lower)}, {num(b.upper)}]"

    stage_contrasts = {s: ", ".join(contrast(s, k, lab) for k, lab in [
        ("zcr_minus_fixed", "ZCR $-$ fixed"), ("zcr_minus_mix", "ZCR $-$ MIX"),
        ("rank_minus_fixed", "rank $-$ fixed"), ("rank_minus_mix", "rank $-$ MIX")]) for s in (3, 4)}
    replicates = int(boot.replicates.iloc[0])
    material = {s: int(rank.loc[(f"stage{s}", "EXP_MIX"), "n_cohorts"] - rank.loc[(f"stage{s}", "EXP_MIX"), "n_nonmaterial"]) for s in (3, 4)}
    boundary = str(zcr3.harm_boundary_cohorts)
    caption = (
        r"\caption{Post hoc comparators on the 22 Stage-3 and 15 Stage-4 cohorts, beside the frozen record (fixed "
        r"threshold, MIX and CBT; P-EXP). ZCR: a robust-scaling model fitted on development data, with each unlabelled "
        r"target batch scaled by its own per-gene median and IQR, at the fixed threshold. EM: label-shift prior adjustment "
        r"of the stored Stage-4 scores (source prior 0.5, or the training case fraction), thresholding the adjusted "
        r"posterior at 0.5; its Stage-3 and E values are in main-text Table~2. Rank: per-sample rank normalisation "
        r"(P-RANK), at the fixed threshold or with MIX fitted on its scores. Pooled R "
        r"$=\sum(\text{BA}-\text{BA}_{\text{fixed}})/\sum(\text{BA}^{*}-\text{BA}_{\text{fixed}})$ over the record's "
        f"material-loss cohorts ({material[3]} in Stage~3, {material[4]} in Stage~4), with BA$_{{\\text{{fixed}}}}$ and "
        r"BA$^{*}$ from P-EXP. Harms: non-material cohorts losing more than 0.05 BA against the P-EXP fixed threshold; the "
        f"Stage-3 ZCR count leaves out {boundary}, which loses exactly 0.050 (a comparison without tolerance gives "
        f"{zcr3.harms}). One-class: cohorts assigned entirely to one class. Mean equal-class Brier score, Stage~3/Stage~4: "
        f"fixed {brier('EXP_FIXED')}, MIX {brier('EXP_MIX')}, CBT {brier('EXP_CBT')}, rank {brier('RANK_FIXED')}, rank with "
        f"MIX {brier('RANK_MIX')}. Mean BA differences with 95\\% hierarchical-bootstrap intervals "
        f"({replicates // 1000}{{,}}{replicates % 1000:03d} replicates; cohorts, then participants; ZCR rescaled and MIX "
        f"refitted in every draw): Stage~3, {stage_contrasts[3]}; Stage~4, {stage_contrasts[4]}. The labels of these "
        r"cohorts were known; none of these comparators was in the Stage-4 protocol, and neither ZCR nor rank "
        r"normalisation was in the Stage-3 protocol.}\label{tab:s_zcr_em}\label{tab:s_rank34_summary}")
    text = "\n".join([
        r"\begin{table*}[!ht]\centering\small\setlength{\tabcolsep}{4pt}",
        r"\begin{tabular}{@{}llrrrrrr@{}}",
        r"\toprule",
        r"Stage & Method & Cohorts & Mean BA & Pooled R & Harms & One-class & Mean AUROC \\",
        r"\midrule",
        *rows,
        r"\bottomrule",
        r"\end{tabular}",
        caption,
        r"\end{table*}", ""])
    return write("s_comparators34.tex", text)


TABLES = [table_rule, table_methods, table_heldout, stage5_details, stage5_eligibility, comparators34, heldout_cohorts]


def main() -> None:
    for build in TABLES:
        build()


if __name__ == "__main__":
    main()
