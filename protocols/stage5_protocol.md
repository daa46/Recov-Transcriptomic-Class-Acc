# Crohn's ileum cross-tissue evaluation: frozen protocol

15 November 2026. Branch `research/ileum-cross-tissue-20261114-fred`, created from
the protected `51cf346`. The protected branch, its manuscript, AI-use statement
and submission artifacts are not changed.

## Question and status

Can a classifier developed on Crohn's **colonic** tissue retain enough ranking on
independently sourced **ileal** tissue for score-only threshold repair to stay
useful? This is a new cross-tissue question. It is not another test on the
already inspected Stage-4 colon and rectal cohorts.

**Status: outcome-blind external evaluation of retrospective public cohorts.**
The cohorts were selected from metadata and data-level eligibility checks, and
no model has scored them. Predictions are written, hashed and committed before
any label is joined. It is not a prospective clinical study. All earlier
Stage-3/4 outcomes were known when this experiment was designed.

## Eligibility (completed and committed before this protocol)

From 57 screened ileum cohorts (metadata audit, review branch `59c1d90`), seven
were unresolved. Each was prepared with the unchanged Stage-4 preparation code
(`ileum_prep.py` re-points its paths and adds the Stage-4 cohorts as used
sources). Rules are unchanged: ≥5 participants per class, recoverable grouping,
single-channel and class-uniform processing, a parseable matrix, no GSM or
exact-vector overlap with any used source, the one-per-centre rule, and ≥80%
coverage of the frozen Crohn's-colon gene list (17,880 genes) with every
included sample ≥80% finite.

| Cohort | Participants (CD / control) | Coverage | Status |
|---|---|---|---|
| GSE68570 | 6 / 5 | 0.962 | eligible |
| GSE186582 | 196 / 25 | 0.909 | eligible |
| GSE199906 | 18 / 25 | 0.978 | eligible |
| GSE215924 | 70 / 9 | 0.994 | eligible |
| E-MTAB-5790 | 36 / 32 (two technical replicates each) | 0.919 | eligible |
| E-MTAB-6593 | 8 / 6 | 0.962 | eligible |
| GSE83448 | 19 / 14 | 0.758 | **ineligible: coverage < 0.80** |

Six ≥ five: the feasibility gate passes. Case and control definitions, flags and
judgement calls are in `configs/`; decisions in `decisions/`; input hashes in
`raw_inputs.csv` and `preparation_ledger.csv`. All were fixed before coverage was
computed and before any prediction.

## Model (frozen; no ileum training or tuning)

- **Primary:** the Stage-4 Crohn's-colon P-EXP classifier (pooled class-balanced
  L2 logistic regression, C = 0.1, training standardisation, 17,880 genes),
  refitted by `stage4_scoring.fit_task_models('cd_colon')`, which refuses unless
  its coefficient hash equals the development record
  (`e2029f28f5141c11cbaab24397d55ff8f99cfffe8078d5cd43049e01dfa039c8`). The
  refit reproduces the stored Stage-4 Crohn's logits exactly
  (`gate_models_linear.json`).
- Score: sample logit; participant score = mean over the participant's samples;
  case = Crohn's disease (source labels only).
- **Secondary (TabPFN):** included only if the source-trained Crohn's TabPFN
  reproduces its committed Stage-4 scores within 1e-4 with identical decisions
  on an **idle** GPU before predictions are made. At freezing time all four GPUs
  were occupied by other users' jobs; a CPU run differed by up to 0.059
  (decisions identical) and failed the tolerance (`gate_models_tabpfn.json`).
  **TabPFN is therefore not part of this experiment.**

## Arms (whole-cohort, transductive; every arm on the same participants)

1. **FIXED:** case iff z ≥ 0.
2. **MIX:** `core.fit_mix(z)` unchanged (unequal variances, `n_init=10`, seed
   2026, higher-mean component = cases, abstention to z ≥ 0 if the smaller weight
   < max(3/n, 0.05) or separation < 1, equal-density crossing, midpoint if none).
3. **BG14:** `published_comparison.fit_bg14(z, core.seed("two_level", "full",
   "ileum", cohort))` unchanged; threshold at the midpoint of the ordered means;
   non-estimable falls back to z ≥ 0 and counts as a failure.

The whole unlabelled cohort fits its threshold, and the same participants are
evaluated. This is not performance on future arrivals.

## Endpoints

Per cohort and arm: AUROC of the raw score; BA (exact fractions), sensitivity,
specificity, confusion counts, predicted-positive rate; the in-sample best-
threshold oracle BA* (labels used for analysis only); **material loss** iff
BA* − BA(FIXED) ≥ 1/10; **harm** iff a loss of more than 1/20 against FIXED on a
non-material cohort; every loss, including those ≤ 0.05; recovered fraction
R = gain / (BA* − BA(FIXED)) on material cohorts; the leave-one-participant-out
split into threshold placement and ranking (`core.loo_decomposition`); MIX
status, weights and separation; BG14 convergence; equal-class Brier and log
loss (sigmoid of the logit for FIXED, the mixture posterior for MIX and BG14;
not population risks).

**Across cohorts** (equal-cohort means; six cohorts):

- Paired differences MIX − FIXED, BG14 − FIXED and BG14 − MIX, with 10,000
  cohort resamples (`numpy.random.default_rng(core.seed("ileum_cross_tissue",
  "bootstrap"))`, percentile 2.5/97.5). With six cohorts these intervals are
  coarse.
- An exact paired sign-flip test of each mean difference over the six cohorts
  (all 64 sign patterns; two-sided), the smallest attainable p being 1/32.
- Within-cohort uncertainty: 2,000 stratified participant resamples per cohort,
  refitting MIX and BG14 in every draw (seed `core.seed("ileum_cross_tissue",
  "cohort_bootstrap", cohort)`).
- Sensitivity: leave-one-cohort-out range, median paired difference,
  participant-weighted mean.

**Pre-specified decision rule (as Stages 3 and 4), per repair:** confirmed iff
there is at least one material-loss cohort, the median R over material cohorts is
≥ 0.5, and harms ≤ max(1, ⌊0.1 × non-material cohorts⌋).

## Interpretation (fixed now)

- **Ranking survives** iff the median cohort AUROC is ≥ 0.75. Every cohort's
  AUROC is reported.
- **A.** Ranking survives, and MIX or BG14 meets the decision rule, or its MIX −
  FIXED (BG14 − FIXED) interval lies above zero.
- **B.** Ranking survives, but neither repair meets either criterion.
- **C.** Ranking does not survive (median AUROC < 0.75), whatever the repairs do.
- **D.** Ranking survives, but no cohort has material loss: the fixed threshold
  transferred and repair cannot be assessed.

The category is reported whichever occurs.

## Secondary: disjoint reference and evaluation participants

Cohorts with ≥24 participants (GSE186582, GSE215924, GSE199906, E-MTAB-5790):
100 label-blind splits each, 16 reference participants
(`core.seed("final_push", "independent", "ileum", cohort, 16, repeat)`); MIX and
BG14 fitted on the reference scores (`core.seed("final_push", "fit", "ileum",
cohort, 16, repeat)`) and evaluated with FIXED on the rest. Cohort mean over
repeats (one-class evaluation sets give no BA and are counted), then the
equal-cohort mean over the four cohorts. A different estimand, never pooled with
the primary analysis.

## Comparison with earlier results (descriptive)

The same model on its own disease's Stage-4 colon/rectal cohorts (frozen
record): fixed 0.827 → MIX 0.917 over 15 cohorts, of which 5 were Crohn's.
Reported for context only.

## Stop conditions

Any input hash, coefficient hash or participant-mapping mismatch stops the run.
A non-finite score excludes that cohort with the reason reported, never
replaced. No cohort is dropped for its result. Nothing is tuned.

## Integrity

`protocol_sha256.json` fingerprints this protocol, the configs, decisions,
ledgers and code. `prediction_manifest.json` (committed before labels) binds
the predictions. `verify.py` imports no analysis or project metric code and
recomputes labels, confusion counts, exact BA, thresholds, paired differences
and intervals, and checks every hash and the protected branch.
