# Recovering Transcriptomic Classification Accuracy from Unlabelled Prediction Scores

Code and results for the paper

> Denali Archer and Frederik Kelbel. *Recovering Transcriptomic Classification Accuracy from
> Unlabelled Prediction Scores.* AI2ASE workshop at AAAI 2027.

A transcriptomic classifier that separates disease from control well in one study can still lose
accuracy in another, because the scores shift and the original decision threshold no longer sits
between the two groups. The paper shows how much of that lost accuracy can be recovered by
re-estimating the threshold from the classifier's scores on the new cohort alone, without
retraining, target disease labels or the original training data.

**MIX** fits a two-component Gaussian mixture with unequal variances to the scores of one cohort and
moves the threshold to where the two fitted components cross (to their midpoint if they do not
cross). When the fit fails its checks (a very small component or weak separation), MIX keeps the
original threshold. **BG14** is the equal-variance mixture of Brümmer and García-Romero (2014),
included for comparison.

## Results

Three sequential retrospective evaluations, each with its protocol fixed before the outcomes were
seen, cover 43 cohorts and 2,158 participants. MIX met its pre-specified success criterion in all
three:

| Evaluation | Cohorts | Mean balanced accuracy, fixed threshold | Mean balanced accuracy, MIX |
|---|---|---|---|
| Stage 3: new atopic-dermatitis and ulcerative-colitis cohorts (1,404 participants) | 22 | 0.68 | 0.88 |
| Stage 4: separately trained classifiers for psoriasis and Crohn's disease | 15 | 0.83 | 0.92 |
| Stage 5: a Crohn's colon classifier applied to ileal tissue | 6 | 0.57 | 0.72 |

Using only prediction scores, MIX reached mean accuracy comparable to reference expression-level
batch correction. In a separate held-out evaluation, BG14 fitted on the scores of 16 unlabelled
participants increased mean balanced accuracy from 0.72 to 0.90; supervised updating first reached
comparable mean performance with eight labelled participants. Additional analyses with the nonlinear
model TabPFN improved mean accuracy in all three evaluations.

## Quick start

Tested on Linux with Python 3.12. The figures also need Ghostscript (`gs`) and the URW Nimbus Sans
fonts. On Debian or Ubuntu: `apt install python3.12-venv ghostscript fonts-urw-base35`.

```sh
make setup     # .venv with the tested environment in requirements.txt
make test      # the tests
make outputs   # every figure and table of the paper, from results/, into outputs/
```

With the tested environment and these fonts, the tables are byte-identical to the paper's and the
figures render identically.

## Re-thresholding your own scores

The scores must be logits with the original decision at zero, one per participant. No labels are
needed.

```python
from recalibration import fit_mix, fit_bg14

fit = fit_mix(scores)            # scores: the logits of one cohort
predictions = scores >= fit.threshold
fit.status                       # "ok", "midpoint_no_root" or "fallback_frozen" (threshold kept at 0)
```

`scripts/recalibrate_scores.py` does the same for a CSV file and writes the new predictions:

```sh
# Fit on 16 randomly chosen participants of one cohort and predict the other 38
.venv/bin/python scripts/recalibrate_scores.py --reference results/stage3/participant_logits.csv \
  --cohort GSE47908 --reference-size 16 --seed 2026 --output predictions.csv --metadata fit.json

# Fit BG14 on one file of scores and apply the threshold to a later file
.venv/bin/python scripts/recalibrate_scores.py --method bg14 \
  --reference reference_scores.csv --evaluation later_scores.csv \
  --id-column sample --score-column logit --output predictions.csv
```

The first command moves the threshold from 0 to -1.3135. The output CSV adds the original and new
predictions, the applied threshold and the fit status; the JSON records the fitted mixture. With
fewer than 16 reference participants the script warns that the fit may be unstable.

## Contents

| Folder | Contents |
|---|---|
| `src/` | The method, installed by `make setup` as the Python package `recalibration`: MIX (`mix.py`) and BG14 (`bg14.py`). |
| `scripts/` | One script per group of figures and tables (below), and `recalibrate_scores.py`. |
| `results/` | The saved results behind every figure and table, by evaluation (below). |
| `protocols/` | The protocols of Stages 3, 4 and 5, each fixed before that evaluation's outcomes were seen. They are included as written, so file paths in them refer to the original project layout. |
| `tests/` | Tests of MIX, BG14 and `recalibrate_scores.py`. |

`results/` has one folder per part of the paper:

| Folder | Contents |
|---|---|
| `development/` | The nine development studies (D) and the five Stage 1–2 cohorts (E): participant scores, preprocessing summaries, where accuracy is lost, method comparisons and the case-fraction and batch-size sensitivity analyses |
| `stage3/` | Stage 3: per-cohort results, decisions, bootstrap intervals, participant scores, preparation ledger, post hoc analyses PH-1 to PH-6, exact recount |
| `stage4/` | Stage 4: the same, plus the development studies, ComBat intervals and the analysis without the residual-valued psoriasis study |
| `stage5/` | Stage 5: linear and TabPFN results, preparation ledger and all comparators |
| `tabpfn/` | TabPFN on the Stage 3 and Stage 4 cohorts |
| `comparators/` | Rank normalisation, ZCR and EM on Stages 3 and 4 |
| `heldout/` | The held-out evaluation with 16 unlabelled reference participants, the BG14 comparison and the label budgets |

The code that produced these results from the expression data is not part of this repository.

## Figures and tables

`make outputs` runs these scripts. Figures go to `outputs/figures/` and tables to `outputs/tables/`.

| Paper | Script (`scripts/`) |
|---|---|
| Figure 1 | `fig1_decomposition.py` |
| Figure 2, Table S25 | `fig2_recovery.py` |
| Figure 3, Figure S1 | `fig3_stage3.py` |
| Figure 4, Figure S2 | `fig4_stage4.py` |
| Figure S3, Tables S9, S14, S20, S21 | `label_budget.py` |
| Tables 1–3, S15, S17, S18, S24 | `tables_main.py` |
| Tables S1, S2, S5–S8, S10–S12 | `tables_supplement.py` |
| Tables S3, S13, S19 | `tables_supplement_stage4.py` |
| Tables S4, S16 | `tables_stage5.py` |
| Tables S22, S23 | `tables_bg14.py` |

## Data availability

Expression data are public datasets from GEO and ArrayExpress (European Bioinformatics Institute);
the cohorts are listed in Tables S1, S10 and S17 of the supplement. This repository contains no
expression data, only classifier scores and results derived from them.

## Licence

Code: MIT licence (`LICENSE`). Results and protocols: CC BY 4.0.

## Citation

If you use this code or these results, please cite the paper; `CITATION.cff` has the details.

```bibtex
@inproceedings{archer2027recovering,
  title     = {Recovering Transcriptomic Classification Accuracy from Unlabelled Prediction Scores},
  author    = {Archer, Denali and Kelbel, Frederik},
  booktitle = {AI2ASE Workshop at the AAAI Conference on Artificial Intelligence},
  year      = {2027}
}
```
