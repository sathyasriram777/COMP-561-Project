"""Stage 5. Matching.

Nearest PWM score within the caliper, same chromosome, GC within tolerance,
without replacement, strongest positives first. Prereg 6.6, 6.7 and 6.11.
"""

import numpy as np
import pandas as pd

from candidates import gc_counts, encode_chromosome

CALIPER_SD = 0.2
GC_TOLERANCE = 1
SEED = 561

OUTPUT_COLUMNS = [
    "site_id",
    "chrom",
    "start",
    "end",
    "strand",
    "pwm_score",
    "gc_count",
    "label",
    "pair_id",
]


def add_gc_counts(frame, fasta, motif_length):
    """Add gc_count over the feature window. -1 where it leaves the chromosome."""
    out = frame.copy()
    values = np.full(len(out), -1, dtype=np.int32)
    for chrom, group in out.groupby("chrom", sort=False):
        codes = encode_chromosome(fasta, chrom)
        values[group.index.to_numpy()] = gc_counts(
            codes, group["start"].to_numpy(), motif_length
        )
    out["gc_count"] = values
    return out


def caliper_width(pos_scores):
    """0.2 SD of the positive score distribution, prereg 6.6."""
    return CALIPER_SD * float(np.std(np.asarray(pos_scores, dtype=float), ddof=1))


def match(pos_frame, pool_frame, caliper, seed=SEED):
    """Pair positives with candidates. Returns (paired table, counts).

    Both frames need chrom, start, end, strand, pwm_score, gc_count.
    """
    rng = np.random.default_rng(seed)

    buckets = {}
    for key, group in pool_frame.groupby(["chrom", "gc_count"], sort=False):
        order = np.argsort(group["pwm_score"].to_numpy(), kind="stable")
        buckets[key] = (
            group["pwm_score"].to_numpy()[order],
            group.index.to_numpy()[order],
        )
    taken = set()

    order = pos_frame.sort_values(
        ["pwm_score", "chrom", "start"], ascending=[False, True, True]
    )
    pairs = []
    counts = {
        "positives": len(pos_frame),
        "positives_no_gc": int((pos_frame["gc_count"] < 0).sum()),
        "matched": 0,
        "dropped_no_candidate": 0,
        "dropped_caliper": 0,
        "ties_broken": 0,
    }

    for positive in order.itertuples():
        if positive.gc_count < 0:
            continue
        best = []
        best_gap = None
        for offset in range(-GC_TOLERANCE, GC_TOLERANCE + 1):
            bucket = buckets.get((positive.chrom, positive.gc_count + offset))
            if bucket is None:
                continue
            scores, labels = bucket
            start = int(np.searchsorted(scores, positive.pwm_score))
            # Nearest unused candidate below, then above.
            for step, probe_range in (
                (-1, range(start - 1, -1, -1)),
                (1, range(start, len(scores))),
            ):
                for probe in probe_range:
                    label = labels[probe]
                    gap = abs(float(scores[probe]) - positive.pwm_score)
                    if best_gap is not None and gap > best_gap:
                        break
                    if label in taken:
                        continue
                    if best_gap is None or gap < best_gap:
                        best, best_gap = [label], gap
                    elif gap == best_gap:
                        best.append(label)
                    break

        if not best:
            counts["dropped_no_candidate"] += 1
            continue
        if best_gap > caliper:
            counts["dropped_caliper"] += 1
            continue

        if len(best) > 1:
            counts["ties_broken"] += 1
            chosen = best[int(rng.integers(len(best)))]
        else:
            chosen = best[0]
        taken.add(chosen)
        counts["matched"] += 1
        pairs.append((positive.Index, chosen, best_gap))

    rows = []
    for pair_id, (positive_index, candidate_index, _) in enumerate(pairs):
        for label, source, index in (
            (1, pos_frame, positive_index),
            (0, pool_frame, candidate_index),
        ):
            row = source.loc[index]
            rows.append(
                {
                    "site_id": f"{row.chrom}:{row.start}-{row.end}:{row.strand}",
                    "chrom": row.chrom,
                    "start": int(row.start),
                    "end": int(row.end),
                    "strand": row.strand,
                    "pwm_score": float(row.pwm_score),
                    "gc_count": int(row.gc_count),
                    "label": label,
                    "pair_id": pair_id,
                }
            )

    table = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    counts["gaps"] = np.array([gap for _, _, gap in pairs])
    return table, counts
