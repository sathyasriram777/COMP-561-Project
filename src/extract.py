"""Stage 6. Sequence extraction.

One FASTA of every window, uppercased because hg19 is soft masked, oriented to
the motif, padded. A row whose window holds an N is dropped with its partner.
"""

import numpy as np
import pandas as pd

FLANK = 15
PADDING = 7
HALF_CONTEXT = FLANK + PADDING

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def window_bounds(start, end):
    """Extraction window for a motif at [start, end)."""
    return start - HALF_CONTEXT, end + HALF_CONTEXT


def extract_window(fasta, chrom, start, end, strand):
    """Uppercased, oriented window, or None if it leaves the chromosome or has an N."""
    low, high = window_bounds(start, end)
    if low < 0 or high > len(fasta[chrom]):
        return None
    sequence = str(fasta[chrom][low:high]).upper()
    if "N" in sequence:
        return None
    if strand == "-":
        sequence = sequence.translate(COMPLEMENT)[::-1]
    return sequence


def write_windows(table, fasta, path, motif_length):
    """Write windows.fa and return (kept table, counts).

    The table carries row_index and is ordered as the FASTA is, by pair_id with
    the positive first, which is the join key for stage 7.
    """
    ordered = table.sort_values(["pair_id", "label"], ascending=[True, False])

    sequences = {}
    dropped_off_end = 0
    dropped_n = 0
    bad_pairs = set()
    for row in ordered.itertuples(index=False):
        low, high = window_bounds(row.start, row.end)
        if low < 0 or high > len(fasta[row.chrom]):
            dropped_off_end += 1
            bad_pairs.add(row.pair_id)
            continue
        sequence = extract_window(fasta, row.chrom, row.start, row.end, row.strand)
        if sequence is None:
            dropped_n += 1
            bad_pairs.add(row.pair_id)
            continue
        sequences[(row.pair_id, row.label)] = sequence

    kept = ordered[~ordered["pair_id"].isin(bad_pairs)].reset_index(drop=True)

    expected = motif_length + 2 * HALF_CONTEXT
    with open(path, "w") as handle:
        for position, row in enumerate(kept.itertuples(index=False)):
            sequence = sequences[(row.pair_id, row.label)]
            if len(sequence) != expected:
                raise ValueError(
                    f"{row.site_id}: window is {len(sequence)} bp, expected {expected}"
                )
            handle.write(f">p{row.pair_id}_l{row.label}_{row.site_id}\n{sequence}\n")

    kept = kept.copy()
    kept["row_index"] = np.arange(len(kept))

    pairs_before = table["pair_id"].nunique()
    counts = {
        "pairs_before": pairs_before,
        "pairs_after": kept["pair_id"].nunique(),
        "pairs_dropped": len(bad_pairs),
        "rows_off_chromosome_end": dropped_off_end,
        "rows_with_n": dropped_n,
        "window_bp": expected,
    }
    return kept, counts
