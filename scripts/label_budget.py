#!/usr/bin/env python3
"""Figure S3 and Tables S20-S21 (MIX and BG14 against supervised updating with a few labels), Table S9 (Stage 3
recounted with exact balanced accuracy) and Table S14 (Stage 4 without cohorts flagged for sample provenance)."""
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'results'
PAPER = ROOT / 'outputs'
TABLES = PAPER / 'tables'
NAMES = {'R_INT': 'Intercept', 'R_PLATT': 'Platt', 'THRESHOLD': 'Threshold', 'EB': 'Empirical Bayes',
         'INT_ORDINARY': 'Intercept (ordinary)', 'PLATT_ORDINARY': 'Platt (ordinary)'}
PRIMARY = ['R_INT', 'R_PLATT', 'THRESHOLD', 'EB']


def save(fig, name):
    """Save, then outline all text with Ghostscript; the PDF records no date or document ID."""
    path = PAPER / 'figures' / (name + '.pdf')
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.outlined-input.pdf')
    fig.savefig(temp, bbox_inches='tight', metadata={'Creator': '', 'Producer': '', 'CreationDate': None, 'ModDate': None})
    subprocess.run(['gs', '-q', '-dNOPAUSE', '-dBATCH', '-sDEVICE=pdfwrite', '-dNoOutputFonts', '-dOmitInfoDate', '-dOmitID', '-dOmitXMP',
                    '-sOutputFile=' + str(path), str(temp)], check=True)
    temp.unlink()
    plt.close(fig)


def table(path, caption, label, head, rows, fmt):
    source = [r'\begin{table}[!htbp]', r'\centering\small', r'\setlength{\tabcolsep}{3pt}',
              r'\begin{tabular}{@{}' + fmt + r'@{}}', r'\toprule', head + r' \\', r'\midrule']
    source += [' & '.join(row) + r' \\' for row in rows]
    source += [r'\bottomrule', r'\end{tabular}', r'\caption{' + caption + '}', r'\label{' + label + '}', r'\end{table}']
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('\n'.join(source) + '\n')


def ci(value, lower, upper, scale=1):
    centre = f'{scale*value:.5f}' if 0 < abs(scale*value) < .0005 else f'{scale*value:.3f}'
    return f'{centre} [{scale*lower:.3f}, {scale*upper:.3f}]'


def main():
    summary = pd.read_csv(RESULTS / 'heldout/label_budget_summary.csv')
    bg = pd.read_csv(RESULTS / 'heldout/label_budget_cohorts.csv')
    colors = ['#0072B2', '#D55E00', '#009E73', '#CC79A7']
    plt.rcParams.update({'font.size': 9, 'legend.fontsize': 9})
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.8), sharey=True)
    for ax, pool, letter in zip(axes, [16, 32], ['A', 'B']):
        d = summary[(summary.pool == pool) & (summary.aggregation == 'mean')]
        base = d.iloc[0]
        budgets = sorted(d.budget.unique())
        x = np.arange(len(budgets))
        ax.axhspan(base.bg14_lower, base.bg14_upper, color='#555555', alpha=.09)
        ax.axhline(base.bg14_ba, color='black', lw=1.3, label='BG14 (16 unlabelled)')
        mix = bg[(bg.pool == pool) & (bg.method == 'MIX16') & (bg.budget == 0)].ba.mean()
        ax.axhline(mix, color='#777777', ls='--', lw=1, label='MIX (16 unlabelled)')
        for j, method in enumerate(PRIMARY):
            g = d[d.method == method].set_index('budget').loc[budgets]
            ax.errorbar(x+(j-1.5)*.045, g.ba, yerr=[g.ba-g.ba_lower, g.ba_upper-g.ba],
                        color=colors[j], marker=['o', 's', '^', 'D'][j], ms=3, lw=1,
                        elinewidth=.6, capsize=1.2, label=NAMES[method])
        ax.set_xticks(x, [str(k) for k in budgets])
        ax.set_xlabel('Random target labels (tested budgets)')
        ax.set_title(f'{letter}  Pool {pool}: {18 if pool == 16 else 9} cohorts')
        ax.set_ylim(.60, 1.005)
        ax.spines[['top', 'right']].set_visible(False)
        ax.grid(axis='y', alpha=.15)
    axes[0].set_ylabel('Held-out balanced accuracy')
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', bbox_to_anchor=(.5, -.19), ncol=3, frameon=False)
    fig.subplots_adjust(wspace=.12, bottom=.18)
    save(fig, 'fig_strongest_label_budget')
    for pool in [16, 32]:
        d = summary[(summary.pool == pool) & (summary.aggregation == 'mean')]
        rows = []
        for method in PRIMARY:
            for r in d[d.method == method].itertuples():
                if r.budget == 0 and method != 'R_INT':
                    continue
                rows.append(['All supervised' if r.budget == 0 else NAMES[method], str(r.budget), f'{r.ba:.3f}',
                             ci(r.delta, r.delta_lower, r.delta_upper), ci(r.harm_difference, r.harm_lower, r.harm_upper, 100)])
        r = d.iloc[0]
        table(TABLES / f's_strongest_budget_{pool}.tex',
            f'Exploratory matched BG14 comparison, pool {pool} ({18 if pool == 16 else 9} cohorts). BG14 uses 16 unlabelled scores, BA {ci(r.bg14_ba, r.bg14_lower, r.bg14_upper)}. Each supervised method uses only its labelled prefix; zero labels gives frozen decisions. Differences are supervised minus BG14. Harm differences are percentage points of split losses greater than 0.05 versus frozen, not the original non-material endpoint. Intervals resample whole cohorts after averaging repeats, paired across methods. Three one-class evaluation splits in one primary cohort have unavailable BA and are excluded identically within each cohort; no cohort is dropped. Intervals are pointwise, without multiplicity adjustment.',
            f'tab:s_strongest_budget_{pool}', r'Method & Labels & BA & $\Delta$BA [95\% CI] & $\Delta$harm pp [95\% CI]', rows, 'lrrcc')
    counts = pd.read_csv(RESULTS / 'stage3/exact_recount_summary.csv')
    rows = [[r.representation, r.convention.capitalize(), str(r.material), str(r.nonmaterial), f'{r.median_recovery:.3f}', str(r.harms), f'{r.pooled_recovery:.3f}'] for r in counts.itertuples()]
    table(TABLES / 's_stage3_exact_recount.tex', 'Stage-3 numerical audit of saved predictions using exact rational BA and the exact best-threshold oracle. Frozen means original floating-code membership; exact means the written gap rule $\\geq0.10$. Harms are strict losses $>0.05$ on that convention\'s non-material cohorts. No original prediction, result file or protocol is changed. Both representations still meet the descriptive rule; the PCA change is also disclosed.',
          'tab:s_stage3_exact_recount', r'Repr. & Convention & Material & Non-material & Median $R$ & Harms & Pooled $R$', rows, 'llrrrrr')
    bio = pd.read_csv(RESULTS / 'stage4/provenance_sensitivity.csv')
    names = {'all_frozen15': 'All frozen cohorts', 'exclude_ambiguous_inferred': 'Exclude ambiguous/inferred', 'exclude_surgical_controls': 'Exclude surgical controls', 'exclude_activity_tissue': 'Exclude activity/tissue flags', 'exclude_union': 'Exclude union of flags'}
    rows = [[names[r.set], 'MIX' if r.method == 'MIX' else 'ComBat', str(r.cohorts), f'{r.fixed:.3f}', f'{r.ba:.3f}', ci(r.gain, r.lower, r.upper)] for r in bio.itertuples()]
    table(TABLES / 's_stage4_provenance_sensitivity.tex', 'Stage-4 results after removing cohorts flagged for their sample provenance (post hoc; saved whole-cohort decisions, unchanged). Cohorts were selected from their metadata alone. Intervals resample cohorts with the fitted decisions held fixed. Ambiguous or inferred labels: GSE280414, GSE295540 and GSE302831; surgical controls: GSE47944, GSE74697, GSE142582 and GSE261086; activity or tissue: GSE36807, GSE228122 and GSE266325. Removing all ten leaves five cohorts that the fixed threshold already classified almost perfectly.',
          'tab:s_stage4_provenance_sensitivity', r'Set & Method & $N$ & Fixed & BA & Gain [95\% CI]', rows, 'llrrrc')


if __name__ == '__main__':
    main()
