"""Step 7. Checks, then the common score band recomputation.

    python src/checks.py

Runs every check PREREGISTRATION.md section 9 requires that the per factor
pipeline does not already produce, then recomputes the comparisons over a
score band shared across the panel.

Writes out/checks.json and prints a report.
"""

import json
import os
import sys

import numpy as np
import pandas as pd
import pyfaidx
from scipy import stats
from sklearn.metrics import average_precision_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import bootstrap as bootstrap_mod  # noqa: E402
import candidates as candidates_mod  # noqa: E402
import matching as matching_mod  # noqa: E402
import positives as positives_mod  # noqa: E402
import pwm as pwm_mod  # noqa: E402
import score as score_mod  # noqa: E402

PANEL = ["MEF2", "E2F4", "MAX"]
MODELS = ["A", "B", "C", "D"]
COMPARISONS = [("B", "A"), ("C", "B"), ("C", "D")]
SECOND_SEED = 1061

DATA = "data"
POS_PATH = f"{DATA}/factorbookMotifPos.txt"
PWM_PATH = f"{DATA}/factorbookMotifPwm.txt"
BED_PATH = f"{DATA}/wgEncodeRegTfbsClusteredV3.GM12878.merged.bed"
FASTA_PATH = f"{DATA}/hg19.main.fa"


def log(message):
    print(message, flush=True)


def balance_checks(pairs):
    """Distribution overlap and tests between the two groups."""
    positives = pairs[pairs["label"] == 1].reset_index(drop=True)
    negatives = pairs[pairs["label"] == 0].reset_index(drop=True)
    out = {}
    for column in ("pwm_score", "gc_count"):
        a = positives[column].to_numpy(dtype=float)
        b = negatives[column].to_numpy(dtype=float)
        out[column] = {
            "mean_positive": float(a.mean()),
            "mean_negative": float(b.mean()),
            "sd_positive": float(a.std(ddof=1)),
            "sd_negative": float(b.std(ddof=1)),
            "mannwhitney_p": float(stats.mannwhitneyu(a, b).pvalue),
            "ks_p": float(stats.ks_2samp(a, b).pvalue),
            "quantiles_positive": [float(np.percentile(a, q)) for q in (5, 25, 50, 75, 95)],
            "quantiles_negative": [float(np.percentile(b, q)) for q in (5, 25, 50, 75, 95)],
        }
    out["pwm_score"]["mean_abs_paired"] = float(
        np.abs(
            positives["pwm_score"].to_numpy() - negatives["pwm_score"].to_numpy()
        ).mean()
    )
    out["pwm_score"]["mean_signed_paired"] = float(
        (positives["pwm_score"].to_numpy() - negatives["pwm_score"].to_numpy()).mean()
    )
    out["gc_count"]["max_abs_paired"] = int(
        np.abs(
            positives["gc_count"].to_numpy() - negatives["gc_count"].to_numpy()
        ).max()
    )
    return out


def fold_checks(pairs):
    """Leakage checks: one fold per site, pairs intact and never split."""
    per_site = pairs.groupby("site_id")["fold"].nunique()
    per_pair = pairs.groupby("pair_id")
    return {
        "sites_in_more_than_one_fold": int((per_site > 1).sum()),
        "pairs_split_across_folds": int((per_pair["fold"].nunique() > 1).sum()),
        "pairs_not_of_size_two": int((per_pair.size() != 2).sum()),
        "pairs_without_one_of_each_label": int(
            (per_pair["label"].sum() != 1).sum()
        ),
        "duplicate_site_ids": int(pairs["site_id"].duplicated().sum()),
    }


def candidate_availability(tf):
    """Per positive, how many candidates were usable. Median and 5th percentile.

    Usable means same chromosome, GC within tolerance, score within the
    caliper. Counted before the without replacement competition, so this is
    availability rather than what each positive actually got.
    """
    matrices = pwm_mod.load_log_odds(PWM_PATH)
    matrix = matrices[tf]
    motif_length = matrix.shape[0]
    fasta = pyfaidx.Fasta(FASTA_PATH)
    regions = positives_mod.load_regions(BED_PATH)

    frame, _ = positives_mod.load_positives(
        tf, POS_PATH, regions, motif_length=motif_length
    )
    scored, _ = score_mod.score_positives(frame, matrix, fasta)
    collapsed, _ = score_mod.collapse_opposite_strand(scored)
    threshold = score_mod.score_threshold(collapsed["pwm_score"])
    listed = candidates_mod.load_listed_sites(POS_PATH, tf)
    pool, _ = candidates_mod.build_pool(matrix, fasta, regions, threshold, listed)
    collapsed = matching_mod.add_gc_counts(
        collapsed.reset_index(drop=True), fasta, motif_length
    )
    caliper = matching_mod.caliper_width(collapsed["pwm_score"])

    buckets = {}
    for key, group in pool.groupby(["chrom", "gc_count"], sort=False):
        buckets[key] = np.sort(group["pwm_score"].to_numpy())

    counts = []
    for row in collapsed.itertuples(index=False):
        if row.gc_count < 0:
            continue
        total = 0
        for offset in range(
            -matching_mod.GC_TOLERANCE, matching_mod.GC_TOLERANCE + 1
        ):
            values = buckets.get((row.chrom, row.gc_count + offset))
            if values is None:
                continue
            low = np.searchsorted(values, row.pwm_score - caliper, side="left")
            high = np.searchsorted(values, row.pwm_score + caliper, side="right")
            total += int(high - low)
        counts.append(total)

    counts = np.array(counts)
    return {
        "positives": int(len(counts)),
        "median": float(np.median(counts)),
        "percentile_5": float(np.percentile(counts, 5)),
        "percentile_25": float(np.percentile(counts, 25)),
        "zero_available": int((counts == 0).sum()),
        "caliper": float(caliper),
    }


def comparison_stats(labels, predictions, pair_ids, seed=bootstrap_mod.SEED):
    observed = {
        comparison: average_precision_score(labels, predictions[comparison[0]])
        - average_precision_score(labels, predictions[comparison[1]])
        for comparison in COMPARISONS
    }
    differences = bootstrap_mod.resample_differences(
        labels, predictions, pair_ids, COMPARISONS, seed=seed
    )
    return {
        f"{a}-{b}": bootstrap_mod.summarise(differences[(a, b)], observed[(a, b)])
        for a, b in COMPARISONS
    }


def main():
    results = {"panel": PANEL, "per_factor": {}, "common_band": {}}

    frames = {}
    for tf in PANEL:
        log(f"{tf}: loading")
        pairs = pd.read_csv(f"out/{tf}/pairs.csv")
        predictions = pd.read_csv(f"out/{tf}/predictions.csv")
        merged = pairs.merge(
            predictions[["site_id", "pair_id", "label"] + [f"pred_{m}" for m in MODELS]],
            on=["site_id", "pair_id", "label"],
            how="inner",
        )
        if len(merged) != len(pairs):
            raise ValueError(f"{tf}: pairs and predictions do not line up")
        frames[tf] = merged

        entry = {
            "balance": balance_checks(merged),
            "folds": fold_checks(merged),
            "model_a_auprc": float(
                average_precision_score(
                    merged["label"].to_numpy(), merged["pred_A"].to_numpy()
                )
            ),
        }
        log(f"  availability: rebuilding pool for {tf}")
        entry["availability"] = candidate_availability(tf)
        log(f"  second seed bootstrap for {tf}")
        entry["second_seed"] = comparison_stats(
            merged["label"].to_numpy(dtype=int),
            {m: merged[f"pred_{m}"].to_numpy() for m in MODELS},
            merged["pair_id"].to_numpy(),
            seed=SECOND_SEED,
        )
        results["per_factor"][tf] = entry

    # Common score band: the overlap of the three factors' positive score ranges.
    lows, highs = [], []
    for tf in PANEL:
        scores = frames[tf].loc[frames[tf]["label"] == 1, "pwm_score"]
        lows.append(float(scores.min()))
        highs.append(float(scores.max()))
    band_low, band_high = max(lows), min(highs)
    results["common_band"]["band"] = [band_low, band_high]
    results["common_band"]["per_factor_range"] = {
        tf: [lows[i], highs[i]] for i, tf in enumerate(PANEL)
    }
    log(f"\ncommon score band: [{band_low:.3f}, {band_high:.3f}]")

    for tf in PANEL:
        merged = frames[tf]
        positive_scores = merged.loc[merged["label"] == 1, ["pair_id", "pwm_score"]]
        in_band = positive_scores.loc[
            positive_scores["pwm_score"].between(band_low, band_high), "pair_id"
        ]
        subset = merged[merged["pair_id"].isin(set(in_band))]
        log(
            f"  {tf}: {subset['pair_id'].nunique()} of {merged['pair_id'].nunique()} "
            f"pairs in band"
        )
        entry = {
            "pairs_in_band": int(subset["pair_id"].nunique()),
            "pairs_total": int(merged["pair_id"].nunique()),
            "auprc": {
                m: float(
                    average_precision_score(
                        subset["label"].to_numpy(), subset[f"pred_{m}"].to_numpy()
                    )
                )
                for m in MODELS
            },
            "comparisons": comparison_stats(
                subset["label"].to_numpy(dtype=int),
                {m: subset[f"pred_{m}"].to_numpy() for m in MODELS},
                subset["pair_id"].to_numpy(),
            ),
        }
        results["common_band"][tf] = entry

    with open("out/checks.json", "w") as handle:
        json.dump(results, handle, indent=2)
    log("\nwritten to out/checks.json")


if __name__ == "__main__":
    main()
