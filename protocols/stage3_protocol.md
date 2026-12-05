# Stage-3 protocol (FROZEN 27 Oct 2026)

**Status:** FROZEN, 27 Oct 2026; approved by the user ("go with your
recommendation", about 23:10 UTC).

`docs/revision/stage3_protocol.sha256` binds the sha256 of three files:

- this document;
- `scripts/revision_stage3_score.py`;
- `src/cohort_shift/revision/stage3_scoring.py`.

The scorer refuses to run if any of them differs. At freeze, no model, score
or prediction of any kind had touched a Stage-3 matrix.

**Rehearsal (code validation).** Before freeze, the identical code ran in
`--rehearsal` mode on the five already-scored external cohorts, into a
scratch directory with no sentinel. It reproduced exactly every committed
value it recomputes:

- 38 of 38 BA cells across FROZEN, MIX, QNT, CBT, CAL-1, CAL-2, PCA_FROZEN
  and PCA_MIX;
- the §10 decision (median R 0.933; confirmed);
- the alarm flags.

**Governing documents:**

- `revision_analysis_spec.md` (frozen `3db317d`; §11 defines Stage 3);
- `stage3_decisions.md` (S3-1 to S3-17);
- `stage3_preparation_ledger.csv` (blind preparation outcomes).

## 1. Cohorts

Every cohort with `status = prepared` in `stage3_preparation_ledger.csv` at
freeze time is scored, without exception. Cohorts with `status = excluded`
are reported with their recorded reasons. No cohort may be added, removed or
substituted after freeze.

Prepared by the blind Workstream B run of 27 Oct 2026: **22 cohorts (7 AD, 15 UC;
1,404 participants)**. The scorer re-verifies each file against the ledger's
`features_sha256`, and the ledger's own sha256 is recorded in the sentinel.

| Accession | Task | Cases/controls (participants) | Frozen-feature coverage | Flags | features_sha256 (prefix) |
|---|---|---|---|---|---|
| GSE5667 | ad_skin | 6/5 | 1.000 | controls_at_minimum_5 | 7dafb0493f3d |
| GSE9452 | active_uc_colon | 8/5 | 1.000 | controls_at_minimum_5 | 025860a25eed |
| GSE13367 | active_uc_colon | 8/10 | 1.000 |  | ac4f11b18867 |
| GSE42911 | active_uc_colon | 5/5 | 0.965 | both_classes_at_minimum_5; paediatric | 0d8798dcf7c1 |
| GSE47908 | active_uc_colon | 39/15 | 1.000 |  | 52b7b7bc91c4 |
| GSE66407 | active_uc_colon | 40/15 | 0.902 | repeated_biopsies_per_participant; custom_cdf_ensembl | 21aab3f54585 |
| GSE75890 | ad_skin | 14/8 | 0.946 |  | e343207e1cd4 |
| GSE83687 | active_uc_colon | 28/49 | 0.868 | surgical_controls; surgical_full_thickness_tissue; non_count_normalisation | 853ff9466d22 |
| GSE97012 | active_uc_colon | 6/27 | 0.842 | s3_9_reprocessed_from_fe_files; repeated_biopsies_per_participant; acquisition_batch_confounded_with_class | 9c7a2fe991a3 |
| GSE107361 | ad_skin | 19/18 | 1.000 | paediatric; same_lab_as_development; within_series_restriction_paediatric_only | ce224aced47f |
| GSE109142 | active_uc_colon | 206/20 | 0.929 | paediatric; non_count_normalisation | a3fd9b13d032 |
| GSE114527 | active_uc_colon | 15/6 | 0.959 |  | dd8b9664ef7c |
| GSE117993 | active_uc_colon | 43/55 | 0.929 | paediatric; non_count_normalisation; s3_9_checked_unbaselined | 21feb095ea0b |
| GSE128682 | active_uc_colon | 14/16 | 0.927 |  | df52f2267a86 |
| GSE178753 | active_uc_colon | 5/5 | 0.980 | both_classes_at_minimum_5 | 1d2ba1adf18c |
| GSE182740 | ad_skin | 10/6 | 1.000 | shared_investigator_with_development | 7b3672a69573 |
| GSE193309 | ad_skin | 28/28 | 0.896 | repeated_biopsies_per_participant; submitter_gene_filter | c19a2253e0c1 |
| GSE193677 | active_uc_colon | 231/236 | 0.961 | repeated_biopsies_per_participant; half_integer_counts | faf999b32caf |
| GSE206171 | active_uc_colon | 42/19 | 0.897 | repeated_biopsies_per_participant; custom_cdf_ensembl | a31f8271c552 |
| GSE232127 | ad_skin | 21/9 | 0.972 |  | d220ca320378 |
| GSE243625 | active_uc_colon | 15/15 | 0.927 | non_count_normalisation | b0d7471b96c8 |
| GSE256050 | ad_skin | 23/6 | 0.938 | non_count_normalisation; controls_elderly_only | d2a293b590d6 |

Excluded during preparation:

- **GSE1710** (active_uc_colon): excluded, frozen-feature coverage 0.5762 < 0.8
- **GSE222070** (active_uc_colon): excluded, frozen-feature coverage 0.6538 < 0.8

The preparation questions are settled by S3-11 to S3-17.

**Pre-declared sensitivity sets.** Each reports the decision-rule
quantities; only the primary set determines confirmation.

| Set | Definition |
|---|---|
| `size_ge_16` / `size_lt_16` | Primary cohorts with ≥ 16 or < 16 participants (S3-12) |
| `without_GSE97012` | Drop GSE97012 (scan batch confounded with class; S3-13) |
| `GSE193309_baseline_only` | Replace GSE193309 with its baseline-visit-only version: participants aggregated over samples with `visit_id=01` in the decision-file `reason` field (S3-14) |
| `one_per_related_centre` | Drop GSE13367, GSE47908, GSE206171, GSE193677 and GSE117993; keep the lowest accession per connected group (S3-16) |
| `without_non_count_normalisation` | Drop cohorts flagged `non_count_normalisation`: GSE83687, GSE109142, GSE117993, GSE243625, GSE256050 (S3-10, S3-17) |
| `P-PCA_primary` | The primary set evaluated with P-PCA frozen and P-PCA MIX |

## 2. Frozen inputs (fixed before any Stage-3 score exists)

| Item | Definition |
|---|---|
| Primary pipeline | P-EXP: the record's final pooled class-balanced L2 logistic model per task, refitted with the record's code and seed (`derive_seed(2026, "external_final_fit", task, pooled_class_balanced_erm, expression)`). Phase 0 and A1 showed that this reproduces the frozen external logits (≤ 9e-16 on AD; all predicted labels identical). Missing Stage-3 features are imputed with development-training medians by the model's own imputer |
| Secondary pipeline | P-PCA (record final fit), reported as a sensitivity analysis |
| Primary repair | MIX (spec §4.1, variant V2), fitted on each cohort's unlabelled P-EXP participant logits |
| Comparators (S3-11) | Frozen raw (z ≥ 0); the record's frozen CAL-2 at 0.5 (`results/calibration/calibrator_parameters.csv`); QNT with π_train = the participant-level development case fraction of the task (AD 0.4762, UC 0.7964); CBT (reference-batch ComBat, `inmoose` 0.9.1, against all development samples of the task, then P-EXP). CBT is the best composition-assuming rung-1 method on D (native mean BA 0.910 vs QNT 0.828, ZCR 0.811) |
| Alarm | Primary: a = \|t_MIX\| / pooled SD > c, with **c = 1.542** (tuned on D; `results/revision/alarm/alarm_summary.json`). Secondary: predicted-positive fraction at frozen < 0.05 or > 0.95 |
| Selection rules (§7) | Chosen on development data only (`results/revision/selection/selection_summary.csv`, 20 candidates). AD (ad_skin): rules 1, 2 and 3 all choose P-EXP + MIX. UC (active_uc_colon): rules 1 and 2 choose P-EXP + MIX; rule 3 chooses P-EXP + CAL-1 (the record's frozen CAL-1 for UC). Default: P-EXP raw. There is no RA Stage-3 cohort. Each chosen pipeline is applied exactly as fitted on development data |
| Participant aggregation | Mean logit over a participant's eligible samples (record rule) |

## 3. Scoring order (outcome-separate, one shot)

1. `scripts/revision_stage3_score.py --one-shot` refuses to run in either
   case:
   - `results/revision/stage3/STAGE3_ONE_SHOT.lock` exists;
   - a bound file's hash differs from `stage3_protocol.sha256`.

   Otherwise it creates the sentinel exclusively (`O_EXCL`, mode 0444),
   holding the timestamp, bound hashes, ledger hash, git commit and alarm
   cut-off. The sentinel status moves `started` → `predictions_fixed` →
   `complete`, or to `failed_after_sentinel`. A failure is never silently
   retried; a retry needs a dated amendment.
2. Verify every prepared feature file against `features_sha256` in the
   ledger.
3. Load features and the **participant mapping only**. The decision files are
   read with the label column dropped.
4. Score P-EXP, P-PCA and CBT, aggregate per participant, and fit MIX, QNT
   and the alarm on the unlabelled logits. Apply the record CAL-1 (UC
   only) and CAL-2.
5. Write all predictions and decisions, then hash them
   (`stage3_predictions.csv`, `stage3_predictions.sha256`).
6. Only then read the labels and join them on participant_id.
7. Compute every endpoint and move the staged outputs atomically to
   `results/revision/stage3/one_shot/`. Never rerun.

## 4. Endpoints and the multi-cohort decision rule (spec §11)

**Per cohort:**

- BA, R, sensitivity/specificity with Clopper–Pearson intervals, confusion
  counts, Brier/NLL, Brier_50/NLL_50 and AUROC, for FROZEN, MIX, QNT, CBT,
  CAL-2, CAL-1 (UC), PCA_FROZEN and PCA_MIX;
- the paired bootstrap MIX − frozen BA (2,000 label-stratified participant
  draws, seed `derive_seed(2026, "revision_bootstrap", "stage3", cohort)`,
  with MIX refitted per draw);
- alarm flags.

**Classification:** material-loss if BA_ceiling − BA_frozen ≥ 0.10 (P-EXP).

**Prospective confirmation of C2** requires both:

- the median MIX R over the Stage-3 material-loss cohorts is ≥ 0.5;
- MIX BA harm > 0.05 occurs in at most max(1, ⌊0.1 × number of non-material
  cohorts⌋) non-material cohorts.

Per-cohort results are reported in full either way. If there are no
material-loss cohorts, the R criterion is "not evaluable", and only harm is
reported.

**Secondary analyses:**

- alarm: flagged k of m material-loss cohorts, false alarms f of g;
- the decision-rule quantities on every pre-declared sensitivity set (§1);
- MIX compared with QNT, CBT and CAL-2;
- selection: each rule's chosen pipeline BA against the default and the
  best evaluated;
- flagged subgroups, reported separately: non-count normalisation (S3-10),
  paediatric (GSE107361, GSE109142), surgical cancer-patient controls
  (GSE83687), class-uniform reprocessing (S3-9).

## 5. Amendments

Any change after freeze needs a dated amendment
(`stage3_protocol_amendment_NN.md`), committed **before** the sentinel
exists. After the sentinel exists, nothing may change. Any later analysis is
labelled post hoc.
