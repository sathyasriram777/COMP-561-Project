"""Driver. Runs stages 2 to 10 for one factor.

    python src/pipeline.py MEF2
    python src/pipeline.py E2F4 --reuse-shape

Every factor goes through identical code with identical parameters. Nothing is
relaxed per factor, so the numbers stay comparable across the panel.

Outputs, under out/<TF>/:
    windows.fa              every window, positives and negatives together
    pairs.csv               matched table with fold and row_index
    shape/                  both tools' output, trimmed in stage 8
    features_{A,B,C,D}.csv  the four tables, keys first
    predictions.csv         pooled held out predictions per model
    summary.json            every count, metric and interval the report needs

--reuse-shape skips the two shape tools when their output already exists and
matches the current windows.fa record count. Useful when iterating on stages 8
to 10, never when the windows themselves may have changed.
"""

import argparse
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pyfaidx
from sklearn.metrics import average_precision_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import bootstrap as bootstrap_mod  # noqa: E402
import candidates as candidates_mod  # noqa: E402
import extract as extract_mod  # noqa: E402
import features as features_mod  # noqa: E402
import matching as matching_mod  # noqa: E402
import positives as positives_mod  # noqa: E402
import pwm as pwm_mod  # noqa: E402
import score as score_mod  # noqa: E402
import train as train_mod  # noqa: E402

DATA = "data"
POS_PATH = f"{DATA}/factorbookMotifPos.txt"
PWM_PATH = f"{DATA}/factorbookMotifPwm.txt"
BED_PATH = f"{DATA}/wgEncodeRegTfbsClusteredV3.GM12878.merged.bed"
FASTA_PATH = f"{DATA}/hg19.main.fa"

MODELS = ["A", "B", "C", "D"]
COMPARISONS = [("B", "A"), ("C", "B"), ("C", "D")]
PRIMARY = {("B", "A"), ("C", "B")}


def log(message):
    print(message, flush=True)


def retention_by_decile(pos_frame, matched_ids):
    """Share of positives retained in each score decile, strongest decile last."""
    scores = pos_frame["pwm_score"].to_numpy()
    retained = pos_frame["site_id_tmp"].isin(matched_ids).to_numpy()
    edges = np.percentile(scores, np.arange(0, 101, 10))
    out = []
    for index in range(10):
        low, high = edges[index], edges[index + 1]
        in_bin = (scores >= low) & (scores <= high if index == 9 else scores < high)
        out.append(
            {
                "decile": index + 1,
                "score_low": float(low),
                "score_high": float(high),
                "positives": int(in_bin.sum()),
                "retained": int(retained[in_bin].sum()),
                "share": float(retained[in_bin].mean()) if in_bin.any() else None,
            }
        )
    return out


def run_shape(tf, outdir, reuse):
    """Run both shape tools unless reuse is allowed and output already fits."""
    shape_dir = f"{outdir}/shape"
    os.makedirs(shape_dir, exist_ok=True)
    records = sum(1 for line in open(f"{outdir}/windows.fa") if line.startswith(">"))

    if reuse:
        present = all(
            os.path.exists(f"{shape_dir}/{name}")
            for name in ["MGW.csv", "ProT.csv", "Roll.csv", "HelT.csv"]
            + [f"deep_{f}.txt" for f in ["MGW", "ProT", "Roll", "HelT"]]
        )
        if present:
            rows = len(pd.read_csv(f"{shape_dir}/MGW.csv"))
            deep_rows = sum(
                1 for line in open(f"{shape_dir}/deep_MGW.txt") if line.strip()
            )
            if rows == records == deep_rows:
                log(f"  shape: reusing existing output, {records} records")
                return
            log("  shape: existing output does not match windows.fa, rerunning")

    here = os.path.dirname(os.path.abspath(__file__))
    log("  shape: DNAshapeR")
    subprocess.run(
        ["Rscript", f"{here}/shape_classic.R", f"{outdir}/windows.fa", shape_dir],
        check=True,
    )
    log("  shape: deepDNAshape, four features")
    subprocess.run(
        ["sh", f"{here}/shape_deep.sh", f"{outdir}/windows.fa", shape_dir], check=True
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("tf")
    parser.add_argument("--reuse-shape", action="store_true")
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args()

    tf = args.tf
    outdir = args.outdir or f"out/{tf}"
    os.makedirs(outdir, exist_ok=True)
    summary = {"tf": tf, "parameters": {
        "pseudocount": pwm_mod.PSEUDOCOUNT,
        "background": list(pwm_mod.BACKGROUND),
        "threshold_percentile": score_mod.THRESHOLD_PERCENTILE,
        "flank": features_mod.FLANK,
        "padding": features_mod.PADDING,
        "site_buffer": candidates_mod.SITE_BUFFER,
        "caliper_sd": matching_mod.CALIPER_SD,
        "gc_tolerance": matching_mod.GC_TOLERANCE,
        "folds": features_mod.N_FOLDS,
        "resamples": bootstrap_mod.N_RESAMPLES,
        "seed": train_mod.SEED,
        "correction_divisor": bootstrap_mod.N_TESTS,
    }}

    log(f"{tf}: loading inputs")
    matrices = pwm_mod.load_log_odds(PWM_PATH)
    matrix = matrices[tf]
    motif_length = matrix.shape[0]
    fasta = pyfaidx.Fasta(FASTA_PATH)
    regions = positives_mod.load_regions(BED_PATH)
    summary["motif_length"] = motif_length
    summary["feature_window"] = features_mod.window_width(motif_length)

    log("  stage 2: positives")
    pos_frame, pos_counts = positives_mod.load_positives(
        tf, POS_PATH, regions, motif_length=motif_length
    )
    summary["stage2"] = pos_counts

    log("  stage 3: score, collapse, threshold")
    scored, score_counts = score_mod.score_positives(pos_frame, matrix, fasta)
    collapsed, collapse_counts = score_mod.collapse_opposite_strand(scored)
    threshold = score_mod.score_threshold(collapsed["pwm_score"])
    summary["stage3"] = {**score_counts, **collapse_counts, "threshold": threshold}

    log("  stage 4: candidate pool")
    listed = candidates_mod.load_listed_sites(POS_PATH, tf)
    pool, pool_counts = candidates_mod.build_pool(
        matrix, fasta, regions, threshold, listed
    )
    summary["stage4"] = {
        **pool_counts,
        "unbound_fraction": (
            pool_counts["candidates"] / pool_counts["above_threshold"]
            if pool_counts["above_threshold"]
            else None
        ),
        "candidates_per_positive": pool_counts["candidates"] / max(len(collapsed), 1),
    }

    log("  stage 5: matching")
    collapsed = matching_mod.add_gc_counts(
        collapsed.reset_index(drop=True), fasta, motif_length
    )
    caliper = matching_mod.caliper_width(collapsed["pwm_score"])
    matched, match_counts = matching_mod.match(collapsed, pool, caliper)
    gaps = match_counts.pop("gaps")
    summary["stage5"] = {
        **match_counts,
        "caliper": caliper,
        "mean_abs_gap": float(np.mean(gaps)) if len(gaps) else None,
        "mean_signed_gap": None,
        "retention": match_counts["matched"] / max(match_counts["positives"], 1),
    }

    collapsed = collapsed.copy()
    collapsed["site_id_tmp"] = (
        collapsed["chrom"].astype(str)
        + ":"
        + collapsed["start"].astype(str)
        + "-"
        + collapsed["end"].astype(str)
        + ":"
        + collapsed["strand"]
    )
    matched_ids = set(matched.loc[matched["label"] == 1, "site_id"])
    summary["retention_by_decile"] = retention_by_decile(collapsed, matched_ids)

    log("  stage 6: sequence extraction")
    kept, extract_counts = extract_mod.write_windows(
        matched, fasta, f"{outdir}/windows.fa", motif_length
    )
    fold_of_chrom, fold_loads = features_mod.assign_folds(regions)
    kept = kept.copy()
    kept["fold"] = kept["chrom"].map(fold_of_chrom)
    kept.to_csv(f"{outdir}/pairs.csv", index=False)
    summary["stage6"] = extract_counts
    summary["fold_loads_bp"] = fold_loads

    positives_rows = kept[kept["label"] == 1].reset_index(drop=True)
    negatives_rows = kept[kept["label"] == 0].reset_index(drop=True)
    signed = (
        positives_rows["pwm_score"].to_numpy() - negatives_rows["pwm_score"].to_numpy()
    )
    summary["stage5"]["mean_signed_gap"] = float(signed.mean())
    summary["balance"] = {
        "pwm_mean_positive": float(positives_rows["pwm_score"].mean()),
        "pwm_mean_negative": float(negatives_rows["pwm_score"].mean()),
        "gc_mean_positive": float(positives_rows["gc_count"].mean()),
        "gc_mean_negative": float(negatives_rows["gc_count"].mean()),
        "max_abs_gc_difference": int(
            np.abs(
                positives_rows["gc_count"].to_numpy()
                - negatives_rows["gc_count"].to_numpy()
            ).max()
        ),
    }

    log("  stage 7: shape features")
    run_shape(tf, outdir, args.reuse_shape)

    log("  stage 8: feature tables")
    _, sequences = features_mod.read_fasta(f"{outdir}/windows.fa")
    classic = features_mod.load_classic(f"{outdir}/shape", motif_length)
    deep = features_mod.load_deep(f"{outdir}/shape", motif_length)
    tables = features_mod.build_tables(kept, sequences, classic, deep, motif_length)
    features_mod.write_tables(tables, kept, fold_of_chrom, outdir)
    summary["stage8"] = {model: table.shape[1] for model, table in tables.items()}

    log("  stage 9: training and evaluation")
    labels = kept["label"].to_numpy(dtype=int)
    predictions = {}
    summary["stage9"] = {}
    for model in MODELS:
        frame = pd.read_csv(f"{outdir}/features_{model}.csv")
        predictions[model] = train_mod.run_cv(frame)
        summary["stage9"][model] = train_mod.evaluate(labels, predictions[model])
        log(
            f"    model {model}: AUPRC {summary['stage9'][model]['auprc']:.4f} "
            f"AUROC {summary['stage9'][model]['auroc']:.4f}"
        )

    prediction_frame = kept[list(train_mod.KEY_COLUMNS)].copy()
    for model in MODELS:
        prediction_frame[f"pred_{model}"] = predictions[model]
    prediction_frame.to_csv(f"{outdir}/predictions.csv", index=False)

    log(f"  stage 10: bootstrap, {bootstrap_mod.N_RESAMPLES} resamples")
    observed = {
        comparison: average_precision_score(labels, predictions[comparison[0]])
        - average_precision_score(labels, predictions[comparison[1]])
        for comparison in COMPARISONS
    }
    differences = bootstrap_mod.resample_differences(
        labels, predictions, kept["pair_id"].to_numpy(), COMPARISONS
    )
    summary["stage10"] = {}
    for comparison in COMPARISONS:
        stats = bootstrap_mod.summarise(differences[comparison], observed[comparison])
        stats["primary"] = comparison in PRIMARY
        name = f"{comparison[0]}-{comparison[1]}"
        summary["stage10"][name] = stats
        shown = (
            f"< {stats['p_value']:.4f}"
            if stats["p_value_is_floor"]
            else f"{stats['p_value']:.4f}"
        )
        log(
            f"    {name}: {stats['observed']:+.4f} "
            f"[{stats['ci_low']:+.4f}, {stats['ci_high']:+.4f}] p {shown}"
        )

    with open(f"{outdir}/summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    log(f"{tf}: done, summary written to {outdir}/summary.json")


if __name__ == "__main__":
    main()
