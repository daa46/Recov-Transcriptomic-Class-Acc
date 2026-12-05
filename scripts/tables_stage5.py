#!/usr/bin/env python3
"""Tables S4 and S16 for Stage 5 (colon-trained classifier applied to ileum): where accuracy is lost, and every
comparator per cohort (outputs/tables/s_decomposition_s5.tex and s_stage5_comparators.tex)."""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "stage5"
OUT = ROOT / "outputs" / "tables"
COLS = [("FIXED", "Fixed"), ("CAL2", "Dev.\\ Platt"), ("QNT", "QNT"), ("ZCR", "ZCR"), ("CBT", "ComBat"), ("MIX", "MIX"), ("BG14", "BG14"),
        ("EM", "EM"), ("RANK_FIXED", "Rank")]


def decomposition() -> None:
    d = pd.read_csv(RESULTS / "linear_cohort_metrics.csv")
    d = d[d.arm == "FIXED"].sort_values("cohort")
    m = d[d.material_loss]
    share = (m.threshold_placement_loss / (1 - m.ba)).median()
    rows = [f"{r.cohort} & {r.auroc:.3f} & {r.ba:.3f} & {r.loo_threshold_ba:.3f} & {r.oracle_ba:.3f} & {r.threshold_placement_loss:.3f} & "
            f"{r.ranking_residual:.3f} & {'yes' if r.material_loss else 'no'} \\\\" for r in d.itertuples()]
    tex = "\n".join([
        r"\begin{table*}[!ht]\centering\small\setlength{\tabcolsep}{4pt}",
        r"\begin{tabular}{@{}lrrrrrrl@{}}",
        r"\toprule",
        r"Cohort & AUROC & BA fixed & BA thr (LOO) & BA* & Placement & Ranking res. & Material loss \\",
        r"\midrule",
        *rows,
        r"\bottomrule",
        r"\end{tabular}",
        r"\caption{Where accuracy is lost on the six Stage-5 cohorts (linear Crohn's-disease classifier, fixed threshold): the values "
        r"behind the Stage-5 panel of the main-text decomposition figure, from the leave-one-participant-out diagnostics of the "
        r"Stage-5 protocol. Columns as in Table~\ref{tab:s_decomp}. Threshold placement accounts for a median "
        f"{share:.2f}" r" of the loss in the five material-loss cohorts.}\label{tab:s_decomp_s5}",
        r"\end{table*}",
        "",
    ])
    (OUT / "s_decomposition_s5.tex").write_text(tex)


def comparators() -> None:
    m = pd.read_csv(RESULTS / "comparators_cohort_metrics.csv")
    s = pd.read_csv(RESULTS / "comparators_summary.csv").set_index("method")
    material = set(json.loads((RESULTS / "comparators_checks.json").read_text())["material_cohorts"])
    ba = m.pivot(index="cohort", columns="method", values="balanced_accuracy")
    rows = []
    for cohort in ba.index:
        name = cohort + ("" if cohort in material else "$^{\\ast}$")
        rows.append(name + " & " + " & ".join(f"{ba.loc[cohort, k]:.3f}" for k, _ in COLS) + r" \\")
    mean = "Mean & " + " & ".join(f"{s.loc[k, 'mean_ba']:.3f}" for k, _ in COLS) + r" \\"
    pooled = "Pooled $R$ & -- & " + " & ".join(f"{s.loc[k, 'pooled_R']:.2f}".replace("-", "$-$") for k, _ in COLS[1:]) + r" \\"
    tex = "\n".join([
        r"\begin{table*}[!ht]\centering\small\setlength{\tabcolsep}{4pt}",
        r"\begin{tabular}{@{}l" + "r" * len(COLS) + r"@{}}",
        r"\toprule",
        "Cohort & " + " & ".join(n for _, n in COLS) + r" \\",
        r"\midrule",
        *rows,
        r"\midrule",
        mean,
        pooled,
        r"\bottomrule",
        r"\end{tabular}",
        r"\caption{Every comparator of main-text Table~2 on the six Stage-5 cohorts: balanced accuracy of the linear Crohn's-disease colon "
        r"classifier, applied unchanged to whole unlabelled cohorts (post hoc; MIX and BG14 as in the frozen evaluation). "
        r"$^{\ast}$The cohort without material loss, on which harm is assessed. Pooled $R$ over the five material-loss cohorts. "
        r"Labels were read only after the Stage-5 "
        r"decisions were hashed. Reference ComBat adjusts ileum expression towards the colon development data.}\label{tab:s_stage5_comparators}",
        r"\end{table*}",
        "",
    ])
    (OUT / "s_stage5_comparators.tex").write_text(tex)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    decomposition()
    comparators()
