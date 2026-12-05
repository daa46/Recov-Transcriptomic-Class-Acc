# Stage-4 protocol (FROZEN 28 Oct 2026)

**Status:** FROZEN, 28 Oct 2026. The user approved the freeze and the one-shot scoring, and accepted the four scorer review items (`open_questions.md` §8: 8a 14-file binding, 8b post-label inflamed subset, 8c CAL-1 descriptive, 8d 4 BLAS threads) as recommended. The freeze comes before the S4-14 target date (6 Nov) because every technical check is complete: 15 cohorts prepared, none pending. The candidate cut-off remains the screen date (28 Oct 2026), so no cohort can enter after the freeze.

- Written by the blind test-preparation workstream (Workstream T).
- Finalised by the scoring-code workstream (Workstream S): final cohort list
  (S4-15 to S4-20), named scorer files, rehearsal results (§6).
- No model, score or prediction of any kind has touched a Stage-4 test
  matrix.
- Under S4-14 the protocol is frozen by 6 Nov 2026, after the technical
  checks close on 4 Nov.

**Binding.** At freeze, `docs/revision/stage4_protocol.sha256` binds the
sha256 of the 14 files below. The candidate is
`docs/revision/stage4_protocol.sha256.draft`; freezing means recomputing it
for the final bytes and saving it without the `.draft` suffix (user's
decision). The scorer refuses to run unless the sidecar binds exactly these
files and every hash matches (`stage4_scoring.BOUND_FILES`,
`verify_bindings`).

- Protocol and scorer:
  - this document;
  - `scripts/revision_stage4_score.py` (CLI);
  - `src/cohort_shift/revision/stage4_scoring.py` (module).
- Test inputs: `docs/revision/stage4_preparation_ledger.csv` (whose
  `features_sha256` column binds each feature file).
- Revision library the scorer imports (MIX, QNT, metrics, pipelines, CBT):
  - `src/cohort_shift/revision/core.py`;
  - `src/cohort_shift/revision/pipelines.py`.
- Frozen development inputs (§2):
  - `configs/stage4_dev/psoriasis_skin.yaml`, `configs/stage4_dev/cd_colon.yaml`;
  - `data/processed/stage4/psoriasis_skin.csv.gz`, `data/processed/stage4/cd_colon.csv.gz`;
  - `results/revision/stage4/development/calibrator_parameters.csv` (CAL-1, CAL-2);
  - `results/revision/stage4/development/source_crossfit_participants.csv` (π_train);
  - `results/revision/stage4/development/final_models.csv` (coefficient hashes);
  - `results/revision/alarm/alarm_summary.json` (c = 1.542).

The Stage-3 binding covered only the first three files. The extension makes
every input that determines a Stage-4 number hash-checked, at the cost that
none of these files may change between freeze and scoring.

**Governing documents:**

- `stage4_decisions.md` (S4-1 to S4-20);
- `stage3_protocol.md` (the template this protocol follows; frozen 0356d7e);
- `revision_analysis_spec.md` (frozen `3db317d`; §11 defines the prospective
  design; R and BA_ceiling as in §2);
- `stage4_preparation_ledger.csv`, `stage4_preparation_notes.md`,
  `stage4_clarification_resolution.csv` (blind preparation outcomes);
- `results/revision/stage4/development/` (development fits, LOSO, calibration;
  Workstream D, commit 6feccbc).

## 1. Cohorts

Every cohort with `status = prepared` in `stage4_preparation_ledger.csv` at
freeze time is scored, without exception. Cohorts with any other status are
reported with their recorded reasons. No cohort may be added, removed or
substituted after freeze.

**Primary set (S4-10): all prepared PSO and CD test cohorts, pooled.**

The cohort table is generated from the ledger. **Final test set after
S4-15 to S4-20 (28 Oct 2026): 15 cohorts, 318 participants**, subject only to
the technical-check deadline of §1.3:

- PSO, 10 cohorts (127 cases / 94 controls): GSE14905, GSE47944, GSE66511,
  GSE74697, GSE114286, GSE142582, GSE205748, GSE280414, GSE295540, GSE302831;
- CD colon, 5 cohorts (48 cases / 49 controls): GSE36807, GSE228122,
  GSE230113, GSE261086, GSE266325.

The decisions behind the final list:

- **S4-15:** GSE166925 moved to CD development (it replaces the ineligible
  GSE230524).
- **S4-16:** development GSE13355 kept as deposited, flagged.
- **S4-17:** GSE268958 and the other Rockefeller and Michigan cohorts stay
  excluded under the same-lab rule.
- **S4-18:** the estimated counts of GSE142582 and GSE295540 are treated as
  counts.
- **S4-19:** GSE280414's four ambiguous "healthy" rows are dropped, giving
  9/5.
- **S4-20:** GSE228122 is kept and flagged `non_count_normalisation`.

<!-- COHORT_TABLE_START (generated from the ledger, 28 Oct 2026) -->
| Accession | Task | Cases/controls (participants) | Samples | Frozen-gene coverage | Value type | Flags | features_sha256 (prefix) |
|---|---|---|---|---|---|---|---|
| GSE14905 | psoriasis_skin | 33/21 | 54 | 1.000 | ArrayAssist log2 |  | a0ee2271ac56 |
| GSE36807 | cd_colon | 13/7 | 20 | 0.912 | RMA log2 | cd_activity_uninflamed; screening_colonoscopy_controls | 592495f9873f |
| GSE47944 | psoriasis_skin | 8/5 | 13 | 0.951 | integer counts | controls_at_minimum_5; surgical_discard_controls; s4_5_resolved_from_publication | 1605c5479260 |
| GSE66511 | psoriasis_skin | 12/12 | 24 | 0.801 | integer counts |  | 25dcdb732662 |
| GSE74697 | psoriasis_skin | 18/16 | 34 | 0.921 | FPKM (per-sample files) | surgical_discard_controls; related_centre_group_kept_lowest_accession; non_count_normalisation | 70f9f2159dc3 |
| GSE114286 | psoriasis_skin | 18/9 | 27 | 0.876 | integer counts | includes_paediatric_participants | c2cbad7c5399 |
| GSE142582 | psoriasis_skin | 5/5 | 10 | 0.856 | estimated transcript counts (expected_counts) | both_classes_at_minimum_5; surgical_discard_controls; expected_counts_fractional | 822b27d8ad60 |
| GSE205748 | psoriasis_skin | 9/9 | 18 | 1.000 | integer counts | psoriatic_arthritis_plaques | a8c28cb04b8e |
| GSE228122 | cd_colon | 6/15 | 21 | 0.945 | kallisto TPM (S3-10) | paediatric; rectum_only; cd_activity_uninflamed; non_count_normalisation; cases_ileal_cd_rectum_spared; partial_transcript_to_gene_mapping | d301cec79ee5 |
| GSE230113 | cd_colon | 10/10 | 20 | 0.934 | integer counts | cd_activity_inflamed | bc168f727251 |
| GSE261086 | cd_colon | 10/8 | 24 | 0.955 | log2(TPM+1) -> TPM (S3-10) | surgical_tissue; surgical_controls; cancer_adjacent_controls; cd_activity_mixed; non_count_normalisation; repeated_biopsies_per_participant | e16c2bf6082e |
| GSE266325 | cd_colon | 9/9 | 18 | 1.000 | integer counts | paediatric; rectum_only; cd_activity_unknown | d7983b8a4841 |
| GSE280414 | psoriasis_skin | 9/5 | 14 | 1.000 | integer counts | ffpe; controls_at_minimum_5; control_provenance_partly_ambiguous | c5a4132ff6cf |
| GSE295540 | psoriasis_skin | 7/6 | 13 | 0.976 | estimated counts (expected_counts) | expected_counts_fractional; control_columns_mapped_by_documented_inference | 73865e7eab6a |
| GSE302831 | psoriasis_skin | 8/6 | 14 | 0.955 | integer counts (per-sample files) | control_source_unstated; lesional_status_inferred | 41a75e4ba5fc |

Total: 15 cohorts (10 PSO, 5 CD); 318 participants.

Not scored (status other than prepared):

- **GSE9686** (cd_colon): excluded, `measurement_compatibility_reference_ratio`: deposited VALUEs are linear ratios of each array to its batch-specific '107' internal-control reference array (GeneSpring 7.3 'normalize to specific samples'; median 1.00, q99 3.42, floor 0.01), i.e. expression relative to a reference RNA rather than single-ch
- **GSE10616** (cd_colon): excluded, `class_uniform_processing`: deposited VALUEs were 'normalized to the internal control for each batch and the mean of the healthy control reference samples' (a label-using step, S3-9 as adopted by S4-7); per-sample CEL files exist, but uniform reprocessing would require RMA with the custo
- **GSE48634** (cd_colon): excluded, `frozen_feature_coverage`: frozen-feature coverage 0.7119 < 0.8
- **GSE63979** (psoriasis_skin): excluded, `same_lab_S4-4`: Same lab as development GSE13355 (University of Michigan) without demonstrably distinct participants; the series pools its samples with GSE54456, which shares participants with GSE13355.
- **GSE66207** (cd_colon): excluded, `same_lab_S4-4`: Same group as development GSE221161 (UNC Chapel Hill, Sheikh/Furey) without demonstrably distinct participants: GSE221161's UNC paediatric CD cohort was followed to surgery, and GSE66207's surgical CD cases include a 15-year-old.
- **GSE75343** (psoriasis_skin): excluded, `same_lab_S4-4`: Same lab as development GSE201827 and GSE212836 (Rockefeller University, Krueger) without demonstrably distinct participants.
- **GSE79704** (psoriasis_skin): excluded, `same_lab_S4-4`: Same lab as development GSE13355 (University of Michigan Dermatology; Gudjonsson also on GSE212836) without demonstrably distinct participants.
- **GSE117405** (psoriasis_skin): excluded, `same_centre_within_test_S4-4`: Same centre (UCSF Liao lab) as the lower-accession test cohort GSE74697, which is kept; participants not demonstrably distinct.
- **GSE166925** (cd_colon): moved_to_development, `moved_to_development_S4-15`: Moved to CD development by decision S4-15 (replaces the ineligible GSE230524); not a test cohort.
- **GSE171012** (psoriasis_skin): excluded, `same_centre_within_test_S4-4`: Same centre (UCSF Liao lab) as the lower-accession test cohort GSE74697, which is kept; participants not demonstrably distinct.
- **GSE203415** (psoriasis_skin): excluded, `same_lab_S4-4`: Same lab as development GSE201827 and GSE212836 (Rockefeller, Krueger/Garcet) without demonstrably distinct participants: the enrolling site (Innovaderm, Montreal) was also an IXORA-R site.
- **GSE268958** (psoriasis_skin): excluded, `same_lab_S4-4`: Same lab as development GSE201827 and GSE212836 (Rockefeller, Krueger/Garcet) without demonstrably distinct participants: IXORA-R (GSE212836) also recruited in Japan and its healthy-control source is undocumented.

Current membership of the sensitivity sets of §1.2 (recomputed mechanically
at freeze):

| Set | Cohorts |
|---|---|
| `pso_only` (10) | GSE14905, GSE47944, GSE66511, GSE74697, GSE114286, GSE142582, GSE205748, GSE280414, GSE295540, GSE302831 |
| `cd_only` (5) | GSE36807, GSE228122, GSE230113, GSE261086, GSE266325 |
| `size_ge_16` (10) | GSE14905, GSE36807, GSE66511, GSE74697, GSE114286, GSE205748, GSE228122, GSE230113, GSE261086, GSE266325 |
| `size_lt_16` (5) | GSE47944, GSE142582, GSE280414, GSE295540, GSE302831 |
| `without_non_count_normalisation` (12) | primary minus GSE74697, GSE228122, GSE261086 |
| `one_per_related_centre` (15) | equals the primary set |
| `cd_active_or_inflamed_only` (2) | GSE230113 (whole); `GSE261086__inflamed` = GSE261086 with controls whole and cases restricted to samples whose reason records `inflammatory state=Inflamed` (built after labels; §1.2, §3) |
| `P-PCA_primary` (15) | primary set, P-PCA |

Flagged subgroups (§5), current membership: FFPE GSE280414; scalp none;
psoriatic-arthritis plaques GSE205748; surgical or cancer-adjacent controls
GSE261086; paediatric GSE228122, GSE266325 (GSE114286 includes two
adolescent cases, flagged `includes_paediatric_participants`); rectum-only
GSE228122, GSE266325; uninflamed or unknown CD activity GSE36807, GSE228122
(uninflamed), GSE266325 (unknown); non-count normalisation GSE74697,
GSE228122, GSE261086.
<!-- COHORT_TABLE_END -->

The scorer re-verifies each feature file against the ledger's
`features_sha256`, and records the ledger's own sha256 in the sentinel.
Feature files are `data/stage4/processed/<GSE>_features.csv.gz` (columns
`sample_id, participant_id, study_id` and the task's frozen `gene__` list in
the development order; missing genes `NA`). Labels are only in
`docs/revision/stage4/<GSE>_sample_decisions.csv`.

### 1.1 Frozen gene lists

| Task | Development matrix | Genes | File sha256 at alignment | Gene-list sha256 |
|---|---|---|---|---|
| psoriasis_skin | `data/processed/stage4/psoriasis_skin.csv.gz` | 18,649 | 7bee5720… | c0248c63… |
| cd_colon | `data/processed/stage4/cd_colon.csv.gz` | 17,880 | d14f3be0… | c079a30b… |

Full values, as checked by the scorer (`stage4_scoring.GENE_LISTS`). The
gene-list hash is sha256 of the `gene__` column names joined by `\n`:

- psoriasis_skin: file
  `7bee57204952c10a67a1d184dcaf82c2463b692c4330b7b5fe7097612f98171f`; gene
  list `c0248c6342fea4a01dbe341522c381e4d501a40e90986b21d86359ba331cf0f9`.
- cd_colon: file
  `d14f3be0b63cf66f38e11d6be5b9cdb9d91c7810603f9b9afa9a6ea5a5ac503f`; gene
  list `c079a30b65b599fb8550e387c85942ba5d5f33ea1b67ff3e05267e1472676746`.

### 1.2 Pre-declared sensitivity sets (S4-11)

Each set reports the decision-rule quantities of §4. Only the primary set
determines confirmation.

| Set | Definition (computed mechanically from the ledger and decision files at freeze) |
|---|---|
| `pso_only`, `cd_only` | Primary cohorts of one task |
| `size_ge_16` / `size_lt_16` | Primary cohorts with ≥ 16 or < 16 participants (cases + controls) |
| `without_non_count_normalisation` | Drop cohorts flagged `non_count_normalisation` (TPM/FPKM/RPKM-only RNA-seq, S4-7) |
| `one_per_related_centre` | Keep the lowest accession per connected group of related centres among the primary cohorts and the development studies of the task; a cohort related to a development study is dropped. In the final preparation no two prepared cohorts share a centre, and no prepared cohort shares a lab with a development study (all such cohorts were excluded under S4-4). The scorer's drop list is therefore empty (`RELATED_DROP = ()`), and this set equals the primary set |
| `cd_active_or_inflamed_only` | CD cohorts whose CD samples are documented as active, inflamed or involved. Cohorts flagged `cd_activity_inflamed` enter whole. Cohorts flagged `cd_activity_mixed` enter as `<GSE>__inflamed`: controls whole, case samples restricted to those whose decision-file `reason` records inflamed/involved tissue (regex `inflammatory state=(inflamed\|involved)`, case-insensitive), with participants aggregated over the kept samples only. Cohorts flagged `cd_activity_uninflamed` or `cd_activity_unknown`, or with no activity flag, are dropped. Because the restriction applies to case samples, it uses labels, so it is built only after the predictions are hashed (§3), from the hashed sample logits. No model is re-applied. MIX, QNT and the alarm are refitted on the restricted, unlabelled participant logits; CBT keeps the whole-cohort ComBat adjustment. If the restriction leaves a single class, the variant is recorded as not evaluable and the set uses the remaining cohorts |
| `P-PCA_primary` | The primary set evaluated with P-PCA fixed-threshold and P-PCA MIX |

### 1.3 Open items before freeze

- **Settled.** The preparation questions Q1 to Q4 of
  `stage4_preparation_notes.md` are settled by S4-17 to S4-20 (28 Oct 2026).
- **Technical-check deadline** (4 Nov 2026, S4-6). The search date of the
  screen (28 Oct 2026) is the cut-off for candidates.
- **If a cohort's status changes**, it is re-prepared blind and the ledger
  regenerated before freeze. The rehearsals of §6 need not be rerun for a
  ledger change, because they do not read the ledger. The binding hashes must
  be recomputed.
- **Scorer design choices for the user's review** (Workstream S, 28 Oct 2026):
  - the extended binding (status block);
  - building `cd_active_or_inflamed_only` after the labels are read (§1.2);
  - CAL-1 reported as a descriptive extra comparator (§2);
  - the pinned BLAS thread count for the development model fits (§2).

## 2. Frozen inputs (fixed before any Stage-4 score exists)

| Item | Definition |
|---|---|
| Primary pipeline (S4-8) | P-EXP: pooled, class-balanced L2 logistic regression on standardised expression, C = 0.1, fitted on all development participants of the task with the original seed scheme (`results/revision/stage4/development/final_models.csv`: PSO 18,649 features, 289 participants, coefficients sha256 a9124fd2…; CD 17,880 features, 210 participants, e2029f28…). Missing test features are imputed with development-training medians by the model's own imputer |
| Secondary pipeline | P-PCA (10 components), same table (PSO 9e386c88…; CD 2366046e…) |
| Primary repair (S4-9) | MIX, variant V2 exactly as frozen (`core.fit_mix`), abstention rule unchanged, fitted on each cohort's unlabelled P-EXP participant logits |
| Comparators (S4-9) | Fixed threshold (z ≥ 0); QNT with π_train = participant-level development case fraction (`core.stage4_training_case_fraction`, from `source_crossfit_participants.csv`: PSO 182/289 = 0.6298, CD 107/210 = 0.5095); CBT (reference-batch ComBat, `inmoose` 0.9.1, against all development samples of the task, then P-EXP); CAL-2 (source-cross-fitted Platt from the three development studies; `calibrator_parameters.csv`, method `cal2_source_crossfit_platt`, pooled class-balanced model, expression) at 0.5. No label-based rungs |
| Descriptive extra | CAL-1 (random-OOF Platt from the development data; `cal1_random_oof_platt`) at 0.5. The Stage-3 scorer reports it, so the Stage-4 scorer does too. It enters no decision and no pre-specified comparison |
| Model refit and verification | Before the sentinel exists, the scorer refits both final models on development data only, under 4 BLAS threads (`FIT_BLAS_THREADS`). It requires the seed and the sha256 of the coefficient vector to equal `final_models.csv`, and refuses otherwise. The development run fitted inside joblib workers limited to 4 BLAS threads. P-PCA's randomized SVD differs at about 1e-7 under other thread counts; P-EXP is unaffected. With 4 threads, all four recorded hashes reproduce exactly (checked 28 Oct 2026) |
| Alarm | a = \|t_MIX\| / pooled SD > c with **c = 1.542** (set on the original development boundaries; not re-tuned). Secondary: predicted-positive fraction at the fixed threshold < 0.05 or > 0.95 |
| Participant aggregation | Mean logit over a participant's eligible samples (record rule); repeated biopsies share `participant_id` in the feature file |

No parameter of any of these is tuned on the new tasks (S4-9).

## 3. Scoring order (outcome-separate, one shot)

1. `scripts/revision_stage4_score.py --one-shot` (`stage4_scoring.run_one_shot`)
   refuses to run if `results/revision/stage4/STAGE4_ONE_SHOT.lock` or
   `results/revision/stage4/one_shot/` exists, or if the sidecar does not bind
   exactly the files of the status block with matching hashes. Before the
   sentinel exists it then runs a label-free, model-free preflight:
   - the ledger;
   - every feature hash;
   - both gene lists and development matrices (§1.1);
   - the presence of each decision file.

   It also refits and verifies the two development-only final models (§2).
   Neither step reads Stage-4 test data beyond file hashes. Only then does it
   create the sentinel exclusively (`O_EXCL`, mode 0444). The sentinel holds:
   - the timestamp;
   - the bound hashes and the ledger hash;
   - the git commit;
   - the alarm cut-off;
   - the BLAS thread count and the verified coefficient hashes.

   The status moves `started` → `predictions_fixed` → `complete`, or to
   `failed_after_sentinel`. A failure is never silently retried; a retry
   needs a dated amendment.
2. Verify every prepared feature file against `features_sha256` in the
   ledger, and the task gene list against §1.1 (again, after the sentinel).
3. Load features and the **participant mapping only**. Decision files are
   read with `usecols = gsm, participant_id`: neither the label nor the
   reason column is read.
4. Score P-EXP, P-PCA and CBT per sample and aggregate per participant. Fit
   MIX (P-EXP and P-PCA), QNT and the alarm on the unlabelled logits, and
   apply CAL-2 (and CAL-1).
5. Write and hash everything fixed so far, into a staging directory:
   - `stage4_participant_logits.csv`;
   - `stage4_predictions.csv`;
   - `stage4_cohort_estimators.csv` (MIX thresholds and status, alarm flags,
     QNT thresholds, ComBat counts);
   - `stage4_sample_logits.csv`.

   A canonical sha256 covers all four (`stage4_predictions.sha256`, also
   written into the sentinel). Stage 3 hashed only the first two.
6. Only then read the labels, and the decision-file `reason` of cohorts
   flagged `cd_activity_mixed`, and join them on `participant_id`/`gsm`.
   Build the `cd_active_or_inflamed_only` variants from the hashed sample
   logits (§1.2). They are written to separate files
   (`stage4_variant_*.csv`) outside the prediction hash.
7. Compute every endpoint and move the staged outputs atomically to
   `results/revision/stage4/one_shot/`. Never rerun.

Outputs (Stage-3 names with the `stage4_` prefix): the hashed files of
step 5, `stage4_metrics.csv`, `stage4_alarm.csv`,
`stage4_bootstrap_mix.csv` and `stage4_decisions.json`. Stage-3's selection
table has no Stage-4 counterpart (there is no selection step). In its place
come the §5 tables `stage4_comparators.csv` and
`stage4_probability_quality.csv`; the subgroups are in
`stage4_decisions.json`. Method names follow this protocol: `FIXED` and
`PCA_FIXED` (Stage 3: `FROZEN`, `PCA_FROZEN`).

`--verify-inputs` runs only steps 2 and 3 (preflight plus `stage4_inputs`).
It creates no sentinel and fits or applies no model, so the inputs can be
checked before freeze.

## 4. Endpoints and the multi-cohort decision rule (S4-10)

**Per cohort:** BA, R, sensitivity and specificity with Clopper–Pearson
intervals, confusion counts, Brier/NLL, Brier_50/NLL_50 and AUROC, for FIXED,
MIX, QNT, CBT, CAL-2, PCA_FIXED and PCA_MIX (plus the descriptive CAL-1); R
and BA_ceiling are taken against P-EXP FIXED (P-PCA FIXED for the PCA rows);
the paired bootstrap MIX − fixed
BA (2,000 label-stratified participant draws, seed
`derive_seed(2026, "revision_bootstrap", "stage4", cohort)`, MIX refitted per
draw); alarm flags.

**Classification (tolerance fixed in advance, erratum 01):** a cohort is
material-loss iff BA_ceiling − BA_fixed ≥ 0.10 − 1e-9 (P-EXP), where
BA_ceiling is the in-sample best-threshold BA on the evaluated participants.

**Harm:** MIX harms a non-material cohort iff BA_fixed − BA_MIX > 0.05 + 1e-9.

**MIX is confirmed on a cohort set iff both hold:**

- the median MIX R over its material-loss cohorts is ≥ 0.5, with
  R = (BA_MIX − BA_fixed) / (BA_ceiling − BA_fixed);
- the number of harmed non-material cohorts is at most
  max(1, ⌊0.1 × number of non-material cohorts⌋).

If a set has no material-loss cohort, the R criterion is "not evaluable" and
only harm is assessed. **Primary set: all PSO and CD test cohorts pooled.**
Per-cohort results are reported in full either way, whatever their
direction.

## 5. Secondary analyses (S4-12, pre-specified)

- Alarm: flagged k of m material-loss cohorts; false alarms f of g (primary
  and secondary rule; material loss with the §4 tolerance).
- For each comparator (QNT, CBT, CAL-2), alongside MIX and with CAL-1
  descriptive, on the primary set (`stage4_comparators.csv`):
  - mean BA;
  - pooled R = Σ(BA_method − BA_fixed) / Σ(BA_ceiling − BA_fixed) over the
    P-EXP material-loss cohorts;
  - median R;
  - the number of harms (> 0.05 + 1e-9) on non-material cohorts.
- Equal-class Brier and log loss (Brier_50, NLL_50) of MIX vs the fixed
  threshold (sigmoid of the raw logit) on the primary set: mean of each,
  mean and median difference, and the number of cohorts where MIX is lower
  or higher (`stage4_probability_quality.csv`).
- The decision-rule quantities on every sensitivity set of §1.2.
- Flagged subgroups, reported separately (membership from the ledger
  `flags`): FFPE (`ffpe`); scalp (`scalp`); psoriatic-arthritis plaques
  (`psoriatic_arthritis_plaques`); surgical or cancer-adjacent controls
  (`surgical_controls`, `cancer_adjacent_controls`); paediatric
  (`paediatric`, `includes_paediatric_participants`); rectum-only
  (`rectum_only`); uninflamed or unknown CD activity
  (`cd_activity_uninflamed`, `cd_activity_unknown`); non-count normalisation
  (`non_count_normalisation`). For each subgroup, `stage4_decisions.json`
  lists its cohorts and the decision-rule quantities, as descriptive
  summaries. An empty subgroup (currently scalp) is reported as empty.

## 6. Rehearsals (S4-13, before freeze)

Both rehearsals run the identical scoring code in `--rehearsal` mode into a
scratch directory with no sentinel:

1. **Original tasks.** The Stage-4 scorer reproduces exactly every committed
   external (E) result it recomputes for the original tasks (Stage-3
   precedent: 38 of 38 BA cells, the §10 decision and the alarm flags).
2. **New tasks.** The scorer runs end to end on the new tasks' development
   LOSO boundaries (3 per task; `results/revision/stage4/development/loso_boundaries.csv`),
   treating each held-out development study as a test cohort. These are
   development data, so this rehearsal involves no test label.

**Results (28 Oct 2026, 17:15–17:21 UTC).** Full report:
`results/revision/stage4/rehearsal/README.md`. Output hashes:
`results/revision/stage4/rehearsal/rehearsal_outputs.sha256`.

- **Run.** `scripts/revision_stage4_score.py --rehearsal
  results/revision/stage4/rehearsal --kind both --jobs 24`, 2,000 bootstrap
  repeats, run with these code hashes:
  - `stage4_scoring.py` `50411fd8c6f60a4ec9fa277753027e3fa4e8c275649de24552429b31ae5b05f2`;
  - `revision_stage4_score.py` `f9c64528fe6894741361114f2c7eb594d137d591af1aa0f3d8ecb7920784b425`;
  - `core.py` `a1a3f5b1…`;
  - `pipelines.py` `a2bd79ce…`.

  These are the hashes in the draft binding.
- **Rehearsal 1 (original tasks, E): reproduced.**
  - **BA cells: 38 of 38 reproduced bit-exactly**, across FIXED, MIX, QNT,
    CBT, CAL-1, CAL-2, PCA_FIXED and PCA_MIX on the five E cohorts. AD CAL-1
    is not estimable in the record, so 2 of the 40 cells are unavailable. The
    committed `ladder_native.csv` must be parsed round-trip exact: pandas'
    default float parser reads 6 of the cells one ulp off (≤ 1.1e-16; e.g.
    the text `0.9166666666666667` is read as `…669`), as in commit 0200231.
    The scorer was not changed for this; only its reproduction check parses
    exactly.
  - **Spec §10 decision reproduced:** material-loss {GSE12021, GSE60709,
    GSE224758}; median R 0.9333 (identical to `lead_claim_decision.json`);
    no harm; C2_LEAD ⇔ confirmed.
  - **Alarm flags (primary and secondary) reproduced for all five cohorts.**
    MIX thresholds agree within 3.6e-15 and alarm statistics within 4.4e-16.
  - **Same outputs as the frozen Stage-3 scorer.** Its own `--rehearsal`,
    run into scratch, gives bit-identical outputs: 158 participant logits ×
    3 representations, 1,173 predictions, 38 metric rows × 22 columns and
    the per-cohort estimators. Only the method names differ
    (FROZEN → FIXED).
  - The 0.10/0.05 tolerances change nothing on E: no E gap lies within 1e-9
    of a boundary.
- **Rehearsal 2 (new tasks, development LOSO): runs end to end and
  reproduces `loso_boundaries.csv` exactly.**
  - **Setup.** Each held-out development study is scored by the P-EXP and
    P-PCA models fitted on the other two studies (record LOSO seeds, 4 BLAS
    threads):
    - CBT reference: the two training studies;
    - π_train: their participant case fraction.
  - **All 12 boundaries reproduce bit-exactly:** n, fixed-threshold BA,
    sensitivity, specificity, predicted-positive fraction, AUROC and BA*. The
    material-loss flags are identical, and the descriptive MIX statuses match
    (`ok` on all 12; thresholds within 3.6e-14).
  - **The `cd_active_or_inflamed_only` path was exercised** on development
    GSE166925 (8 of 14 CD participants kept, aggregated over inflamed
    samples; 38 controls whole).
  - **CAL-1/CAL-2 here are in-sample.** The development calibrators were
    fitted with the held-out study's labels, so these columns are a code-path
    check only. These are development data, so the numbers below are
    descriptive, not evidence about the test.

  | Task | Held-out study | BA fixed | BA* | MIX | CBT | QNT | CAL-2 | AUROC | Alarm (a) |
  |---|---|---|---|---|---|---|---|---|---|
  | psoriasis_skin | GSE13355 | 0.500 | 1.000 | 1.000 | 0.991 | 0.750 | 0.569 | 1.000 | yes (14.49) |
  | psoriasis_skin | GSE201827 | 0.500 | 0.964 | 0.957 | 0.900 | 0.843 | 0.500 | 0.942 | yes (18.87) |
  | psoriasis_skin | GSE212836 | 0.907 | 0.944 | 0.907 | 0.888 | 0.925 | 0.500 | 0.973 | no (0.37) |
  | cd_colon | GSE126124 | 0.500 | 0.907 | 0.784 | 0.839 | 0.812 | 0.500 | 0.945 | yes (7.47) |
  | cd_colon | GSE166925 | 0.500 | 0.895 | 0.850 | 0.782 | 0.776 | 0.487 | 0.923 | yes (6.33) |
  | cd_colon | GSE221161 | 0.511 | 0.932 | 0.927 | 0.882 | 0.909 | 0.500 | 0.981 | yes (2.88) |

  Over the 6 boundaries:
  - **Material loss:** 5 of 6 boundaries.
  - **MIX:** median R 0.985, pooled R 0.918, 0 harms.
  - **CBT:** pooled R 0.861. **QNT:** 0.722. **CAL-2:** 0.021, with 1 harm
    (GSE212836).
  - **P-PCA:** median R 0.954.
  - **Alarm:** 5/5 material-loss boundaries flagged, 0/1 false alarms.
  - **Probability quality:** mean Brier_50 falls from 0.418 (fixed) to 0.081
    (MIX).
- **Output hashes.**
  - Canonical prediction hashes: `original_tasks_E`
    `6885b180fe5a84998bb30c2ef7924f0f200cbf673ca7358e0b3441f2abaca154`;
    `new_tasks_development_loso`
    `2c1ac8ed8fdfa505f4b44a65d8ec790840f23464525bd921bf579c7af61fbce2`.
  - `rehearsal_outputs.sha256` (30 files) has sha256
    `79f0f0bd541ee85518e498a16af92ef35a59720029d7baf129036d24be463431`.
- **Before freeze.** Any change to a bound code file after this run (any
  file other than this document and the ledger) requires rerunning both
  rehearsals.

## 7. Integrity (S4-13)

- Protocol and scoring code are sha256-bound before scoring (see the status
  block at the top). Scorer: `scripts/revision_stage4_score.py` (CLI) and
  `src/cohort_shift/revision/stage4_scoring.py` (module), built function by
  function from the frozen Stage-3 scorer. Tests:
  `tests/test_revision_stage4_scoring.py`. They cover:
  - sentinel and output-directory refusal;
  - binding refusal without creating the sentinel;
  - the label-free input stage (decision files without a label column);
  - labels and reasons read only after the prediction hash exists;
  - the 0.10 and 0.05 tolerance boundaries;
  - the decision quantities and comparator summaries on toy data;
  - the inflamed-sample rule.
- Predictions, sample logits and per-cohort decisions are written and hashed
  before any test label is read (§3).
- A write-once sentinel prevents re-scoring. A one-shot output directory that
  already exists also blocks the run.
- Preparation integrity: the preparer imports no model, calibration,
  threshold or evaluation module (fail-closed guard and unit test); no
  statistic relating expression to labels was computed; feature matrices are
  label-free; decision files hold the labels (see
  `stage4_preparation_notes.md`).
- Results are reported whatever their direction.

## 8. Amendments

Any change after freeze needs a dated amendment
(`stage4_protocol_amendment_NN.md`), committed **before** the sentinel
exists. After the sentinel exists, nothing may change. Any later analysis is
labelled post hoc.
