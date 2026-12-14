"""Stage 3. Score positives, collapse opposite strand overlaps, set threshold.

The PWM scores the motif only, not the feature window. The matrix has L
positions and the motif is L long, so this is forced by the design. Flanking
sequence enters later as shape or one hot features, never as PWM score.
INSTRUCTIONS.md open decision 5.

Order within this stage: score, then collapse, then threshold. The collapse
needs scores to decide which row to keep, and the threshold must be the 1st
percentile of the rows that survive, not of rows that were later dropped.

Opposite strand collapse, INSTRUCTIONS.md open decision 2 as resolved: where
two sites of the same factor overlap on opposite strands they are one locus
read from both directions, and the lower scoring row goes. Same strand
overlaps are kept.
"""

import numpy as np
import pandas as pd

BASES = "ACGT"
BASE_INDEX = {base: index for index, base in enumerate(BASES)}
COMPLEMENT = str.maketrans("ACGT", "TGCA")

# prereg 6.3
THRESHOLD_PERCENTILE = 1.0


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def score_sequence(matrix, sequence):
    """log2 odds total for one L long sequence, or None if it holds an N.

    The sequence must already be uppercased and oriented. Anything outside
    ACGT returns None rather than scoring, since hg19 contains N and a lookup
    on an unexpected letter would either crash or score silently wrong.
    """
    if len(sequence) != matrix.shape[0]:
        raise ValueError(
            f"sequence is {len(sequence)} long, matrix has {matrix.shape[0]} positions"
        )
    total = 0.0
    for position, base in enumerate(sequence):
        index = BASE_INDEX.get(base)
        if index is None:
            return None
        total += matrix[position, index]
    return float(total)


def motif_sequence(fasta, chrom, start, end, strand):
    """Uppercased motif sequence, reverse complemented on the minus strand."""
    sequence = str(fasta[chrom][start:end]).upper()
    if strand == "-":
        sequence = reverse_complement(sequence)
    return sequence


def score_positives(frame, matrix, fasta):
    """Add a pwm_score column. Returns (DataFrame, counts).

    Rows whose motif contains an N are dropped and counted, since they cannot
    be scored and would otherwise propagate a missing value into the matching.
    """
    scores = []
    for row in frame.itertuples(index=False):
        sequence = motif_sequence(fasta, row.chrom, row.start, row.end, row.strand)
        scores.append(score_sequence(matrix, sequence))

    scored = frame.copy()
    scored["pwm_score"] = scores
    has_n = scored["pwm_score"].isna()
    counts = {"scored": int((~has_n).sum()), "dropped_n_in_motif": int(has_n.sum())}
    return scored.loc[~has_n].reset_index(drop=True), counts


def collapse_opposite_strand(frame):
    """Drop the lower scoring row of each opposite strand overlap.

    Rows are visited in descending score. A kept row removes every row that
    overlaps it on the opposite strand. A row already removed cannot remove
    others, so a chain A(+) B(-) C(+) in which A and C do not overlap keeps
    both A and C.

    Ties are broken by chrom, start, strand, which is deterministic and does
    not depend on input row order. For a palindromic motif the two readings of
    a locus score almost identically, so this tie break decides which of two
    windows shifted by 2 bp is kept.
    """
    if frame.empty:
        return frame.copy(), {"kept": 0, "dropped_opposite_strand": 0}

    ordered = frame.sort_values(
        ["pwm_score", "chrom", "start", "strand"], ascending=[False, True, True, True]
    )

    by_chrom = {}
    for chrom, group in frame.groupby("chrom", sort=False):
        group = group.sort_values("start")
        by_chrom[chrom] = (
            group["start"].to_numpy(),
            group["end"].to_numpy(),
            group["strand"].to_numpy(),
            group.index.to_numpy(),
        )

    removed = set()
    kept = []
    for row in ordered.itertuples():
        if row.Index in removed:
            continue
        kept.append(row.Index)
        starts, ends, strands, labels = by_chrom[row.chrom]
        # Overlapping rows start before this row ends and end after it starts.
        first = np.searchsorted(starts, row.start - (row.end - row.start), side="left")
        last = np.searchsorted(starts, row.end, side="left")
        for position in range(first, last):
            label = labels[position]
            if label == row.Index or label in removed:
                continue
            if starts[position] < row.end and row.start < ends[position]:
                if strands[position] != row.strand:
                    removed.add(label)

    collapsed = frame.loc[sorted(kept)].reset_index(drop=True)
    counts = {"kept": len(collapsed), "dropped_opposite_strand": len(removed)}
    return collapsed, counts


def score_threshold(scores):
    """The 1st percentile of the positive scores, prereg 6.3.

    numpy's default linear interpolation between the two neighbouring order
    statistics. With thousands of positives the two neighbours are close, so
    the interpolation rule moves the threshold very little.
    """
    return float(np.percentile(np.asarray(scores, dtype=float), THRESHOLD_PERCENTILE))
