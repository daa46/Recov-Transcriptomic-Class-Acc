#!/usr/bin/env python3
"""Re-threshold a classifier's prediction scores on one cohort, without labels.

The input CSV needs a participant ID column and a score column (by default participant_id and
logit_exp; the score is the classifier's logit, with the original decision at zero). No labels are
read. Two fits are available:
  --method mix   unequal-variance Gaussian mixture; keeps threshold zero when the fit fails its checks
  --method bg14  equal-variance Gaussian mixture of Brummer and Garcia-Romero (2014)

Example: python scripts/recalibrate_scores.py --reference results/stage3/participant_logits.csv
--cohort GSE5667 --output predictions.csv. With --evaluation, the threshold is fitted on --reference only and applied
to the separate evaluation CSV; --reference-size splits one file at random into the two parts.
"""
import argparse
import json
import time
import tracemalloc
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd

from recalibration import fit_bg14, fit_mix

FAILED = {"mix": "fallback_frozen", "bg14": "nonestimable"}


def read_scores(path, cohort, minimum_n=2, id_column="participant_id", score_column="logit_exp"):
    # Explicit column selection prevents an incidental label column being read.
    header = pd.read_csv(path, nrows=0).columns
    missing = [c for c in (id_column, score_column) if c not in header]
    if missing:
        raise ValueError(f"{path} has no column {', '.join(missing)}; name the columns with --id-column and --score-column")
    columns = [id_column, score_column] + (["cohort"] if "cohort" in header else [])
    frame = pd.read_csv(path, usecols=columns, dtype={id_column: str, score_column: float})
    frame = frame.rename(columns={id_column: "participant_id", score_column: "logit_exp"})
    if cohort:
        if "cohort" not in frame:
            raise ValueError("--cohort requires a cohort column")
        frame = frame[frame.cohort == cohort].copy()
    if "cohort" in frame and frame.cohort.nunique() > 1:
        raise ValueError("Select one study with --cohort; do not mix study environments")
    if (len(frame) < minimum_n or not frame.participant_id.is_unique or frame.participant_id.isna().any()
            or not np.isfinite(frame.logit_exp).all()):
        raise ValueError("Need unique, nonmissing participant IDs and finite scores; aggregate repeated biopsies in logit space first")
    frame = frame.sort_values("participant_id").reset_index(drop=True)
    return frame


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--evaluation", type=Path)
    parser.add_argument("--cohort")
    parser.add_argument("--reference-size", type=int, help="Label-blind split of one score file into reference and evaluation participants")
    parser.add_argument("--method", choices=("mix", "bg14"), default="mix", help="Threshold fit (default: mix)")
    parser.add_argument("--id-column", default="participant_id", help="Participant ID column (default: participant_id)")
    parser.add_argument("--score-column", default="logit_exp", help="Score column, a logit with the original threshold at zero (default: logit_exp)")
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--metadata", type=Path, help="Save fit parameters, thresholds, warnings and resource measurements as JSON")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.reference_size is not None and args.evaluation:
        raise ValueError("Use either --reference-size or --evaluation")
    for target in (args.output, args.metadata):
        if target is not None and target.resolve() in {p.resolve() for p in (args.reference, args.evaluation) if p}:
            raise ValueError("Output paths must not overwrite score inputs")
    if args.metadata is not None and args.metadata.resolve() == args.output.resolve():
        raise ValueError("CSV and metadata outputs must differ")
    columns = {"id_column": args.id_column, "score_column": args.score_column}
    reference = read_scores(args.reference, args.cohort, **columns)
    evaluation = read_scores(args.evaluation, args.cohort, minimum_n=1, **columns) if args.evaluation else reference.copy()
    if args.reference_size is not None:
        if not 2 <= args.reference_size < len(reference):
            raise ValueError("Reference size must be >=2 and leave at least one evaluation participant")
        order = np.random.default_rng(args.seed).permutation(len(reference))
        evaluation = reference.iloc[order[args.reference_size:]].copy()
        reference = reference.iloc[order[:args.reference_size]].copy()
    if args.evaluation and set(reference.participant_id) & set(evaluation.participant_id):
        raise ValueError("Reference and evaluation participants overlap")
    tracemalloc.start()
    started = time.perf_counter()
    fit = (fit_mix if args.method == "mix" else fit_bg14)(reference.logit_exp.to_numpy(), args.seed)
    elapsed = time.perf_counter()-started
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    failed = fit.status == FAILED[args.method]
    evaluation["original_prediction"] = (evaluation.logit_exp >= 0).astype(int)
    evaluation["research_prediction"] = (evaluation.logit_exp >= fit.threshold).astype(int)
    evaluation["equal_prior_probability"] = fit.probability(evaluation.logit_exp.to_numpy())
    evaluation["threshold"] = fit.threshold
    evaluation["original_threshold"] = 0.0
    evaluation["proposed_threshold"] = fit.threshold if not failed else np.nan
    evaluation["status"] = fit.status
    evaluation.rename(columns={"participant_id": args.id_column, "logit_exp": args.score_column}).to_csv(args.output, index=False)
    warnings = ["Class composition, biological component identity and target ranking cannot be verified from scores alone.",
                "Equal-prior component probabilities are not calibrated population disease risks."]
    if len(reference) < 16:
        warnings.append("Fewer than 16 reference participants: the observed operating envelope shows substantial small-batch instability.")
    if failed:
        warnings.append("Abstention retains threshold zero; it does not certify the original decisions." if args.method == "mix"
                        else "The BG14 fit could not be estimated; threshold zero is kept, which does not certify the original decisions.")
    fit_values = asdict(fit) if args.method == "mix" else {"threshold": fit.threshold, **{k: v for k, v in asdict(fit).items() if k != "fit_seconds"},
                                                             "separation": fit.separation}
    metadata = {"setting": "independent batch" if args.evaluation or args.reference_size else "transductive",
                      "seed": args.seed, "original_threshold": 0.0,
                      "proposed_threshold": fit.threshold if not failed else None,
                      "applied_threshold": fit.threshold, "warnings": warnings,
                      "fit_seconds": elapsed, "reference_score_array_bytes": int(reference.logit_exp.to_numpy().nbytes),
                      "traced_fit_peak_bytes": peak, "memory_scope": "Python-traced fit allocations only; not total RSS, classifier storage or preprocessing",
                      "reference_n": len(reference), "evaluation_n": len(evaluation), **fit_values,
                      "scope": "Research only; component identities and target ranking are unverified without labels."
                      " Abstention retains threshold zero and does not certify its accuracy. Not validated for clinical diagnosis.",
                      "method": args.method.upper()}
    if args.metadata:
        args.metadata.write_text(json.dumps(metadata, indent=2, default=float)+"\n")
    print(json.dumps(metadata, indent=2, default=float))


if __name__ == "__main__":
    main()
