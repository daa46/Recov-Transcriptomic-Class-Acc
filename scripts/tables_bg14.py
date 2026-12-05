#!/usr/bin/env python3
"""Tables S22 and S23: MIX against the published equal-variance rule BG14 and ablations, held-out evaluation
(outputs/tables/s_published_summary.tex and s_published_probability.tex)."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "heldout"
TABLES = ROOT / "outputs" / "tables"
NAMES = {"FROZEN": "Frozen", "MIX": "MIX", "BG14": "BG14 plug-in", "TIED_GATE": "Tied + gate",
         "HET_NO_GATE": "Unequal, no gate", "HET_MID": "Unequal midpoint + gate"}


def fmt(x):
    return "--" if pd.isna(x) else f"{x:.3f}"


def table(name, columns, rows, caption, label):
    lines = [r"\begin{table}[!htbp]", r"\centering\small", r"\setlength{\tabcolsep}{4pt}",
        r"\begin{tabular}{@{}"+"l"+"r"*(len(columns)-1)+r"@{}}", r"\toprule",
        " & ".join(columns)+r" \\", r"\midrule"]
    lines += [" & ".join(row)+r" \\" for row in rows]
    lines += [r"\bottomrule", r"\end{tabular}", r"\caption{"+caption+"}", r"\label{"+label+"}", r"\end{table}", ""]
    (TABLES / name).write_text("\n".join(lines))


def main():
    summary = pd.read_csv(RESULTS / "bg14_summary.csv")
    primary = summary[summary.panel == "primary16"].set_index("method")
    TABLES.mkdir(parents=True, exist_ok=True)
    rows = []
    for _, r in summary.iterrows():
        panel = {"primary16": "16; 18", "secondary8_all28": "8; 28", "secondary8_matched18": "8; matched 18"}[r.panel]
        rows.append([panel, NAMES[r.method], fmt(r.ba), fmt(r.median_ba),
                     fmt(r.gain_ba)+" ["+fmt(r.gain_lower)+", "+fmt(r.gain_upper)+"]",
                     f"{100*r.harm:.1f}", f"{100*r.abstained:.1f}"])
    table("s_published_summary.tex", ["Ref.; cohorts", "Method", "BA", "Median BA", "Gain [95\\% CI]", "Harm \\%", "Gate \\%"], rows,
        "Exploratory published-method comparison. Repeat means precede equal-cohort averaging; shared 10,000-draw cohort bootstraps give pointwise gain intervals. All six methods use the same evaluation participants within each split. Reference-size panels differ in evaluation membership. Harm is a loss greater than 0.05 BA against frozen on any evaluable split; gate means deliberate retention of the frozen rule, not numerical failure. Each method has three unavailable-BA splits at size 16 and one at size 8.", "tab:s_published_summary")
    rows = []
    for method, r in primary.iterrows():
        rows.append([NAMES[method], *[fmt(r[k]) for k in ("sensitivity", "specificity", "brier50", "nll50", "ba_split_sd", "threshold_scaled_sd")]])
    table("s_published_probability.tex", ["Method", "SEN", "SPC", "Brier$_{50}$", "NLL$_{50}$", "Split SD", "Threshold SD"], rows,
        "Probability and variability summaries for the primary comparison with 16 reference participants. Brier$_{50}$ and NLL$_{50}$ (negative log-likelihood) weight both classes equally and use equal-prior component probabilities. With unequal variances, the MIX probability can exceed 0.5 outside the region its threshold classifies as cases. The midpoint ablation gives no probabilities. Split SD averages the within-cohort SDs of BA; threshold SD divides each within-cohort SD of the applied threshold by the SD of the full cohort's scores.", "tab:s_published_probability")


if __name__ == "__main__":
    main()
