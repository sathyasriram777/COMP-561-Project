"""Stage 6. Sequence extraction.

For every row of the matched table, extract motif length plus 44 bp centred on
the site: the feature window of motif plus 30, and 7 bp of padding each side
that the shape tools consume and that is trimmed away in stage 7.

Rules this stage implements:
  Uppercase everything, because hg19 is soft masked in lowercase and a PWM or
  shape lookup keyed on ACGT fails silently or crashes on lowercase.
  Reverse complement minus strand rows, so every window reads in the motif's
  own orientation.
  Drop a row whose window leaves the chromosome or contains an N, and drop its
  partner with it, so pairs stay intact. INSTRUCTIONS.md decision 4.

One FASTA per factor holds every window, positives and negatives together, so
both shape tools read byte identical sequence.

FASTA order is the join key for stage 7. Both tools return one line per input
sequence in input order, so the returned table carries row_index, the 0 based
position of each row in the file.
"""

import numpy as np
import pandas as pd

# prereg 6.4 and 6.5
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

    The returned table is the matched table minus dropped pairs, with
    row_index added, ordered as the FASTA is: by pair_id, positive first.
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
