"""Stage 2. Positives.

Selects the Factorbook sites for one factor that are strictly contained in the
GM12878 active regions, on main chromosomes.

Containment rule, INSTRUCTIONS.md stage 2 and PREREGISTRATION.md section 3:
both ends of the motif must lie inside a single active region. A motif
straddling a region boundary is dropped. The feature window and padding around
a kept motif may extend past the region edge, so no window length enters here.

This stage does not deduplicate. Opposite strand overlaps are collapsed in
stage 3, where PWM scores exist to decide which row to keep.
"""

import bisect
from collections import defaultdict

import pandas as pd

MAIN_CHROMS = frozenset([f"chr{i}" for i in range(1, 23)] + ["chrX"])

# factorbookMotifPos.txt columns, 0 based. Column 0 is the UCSC bin and column
# 5 is Factorbook's own score, both ignored. See INSTRUCTIONS.md section 3.2.
COL_CHROM, COL_START, COL_END, COL_NAME, COL_STRAND = 1, 2, 3, 4, 6


def load_regions(path):
    """Return {chrom: (starts, ends)} from the merged active region BED.

    Both lists are sorted by start. Raises if any two regions on a chromosome
    overlap, since the file is merged and later code assumes a position falls
    in at most one region.
    """
    by_chrom = defaultdict(list)
    with open(path) as handle:
        for lineno, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"{path} line {lineno}: expected at least 3 columns")
            by_chrom[fields[0]].append((int(fields[1]), int(fields[2])))

    regions = {}
    for chrom, intervals in by_chrom.items():
        intervals.sort()
        for (start, end), (next_start, _) in zip(intervals, intervals[1:]):
            if next_start < end:
                raise ValueError(
                    f"{path}: {chrom} regions overlap, {start}-{end} and "
                    f"{next_start}-, but the file should be merged"
                )
        regions[chrom] = (
            [start for start, _ in intervals],
            [end for _, end in intervals],
        )
    return regions


def is_contained(regions, chrom, start, end):
    """True if [start, end) lies wholly inside one active region."""
    if chrom not in regions:
        return False
    starts, ends = regions[chrom]
    index = bisect.bisect_right(starts, start) - 1
    if index < 0:
        return False
    return end <= ends[index]


def overlaps(regions, chrom, start, end):
    """True if [start, end) touches any active region, contained or not."""
    if chrom not in regions:
        return False
    starts, ends = regions[chrom]
    index = bisect.bisect_right(starts, start) - 1
    for candidate in (index, index + 1):
        if 0 <= candidate < len(starts):
            if starts[candidate] < end and start < ends[candidate]:
                return True
    return False


def load_positives(tf, pos_path, regions, motif_length=None):
    """Return (DataFrame, counts) of contained sites for one factor.

    DataFrame columns: chrom, start, end, strand. Sorted by chrom, start, end.
    counts records what each filter removed, for the report's counts table.

    motif_length, when given, is asserted against every kept span. That catches
    a v-JUN style factor whose listed spans disagree with its PWM length.
    """
    rows = []
    counts = {"lines": 0, "name": 0, "main_chroms": 0, "contained": 0, "straddling": 0}
    with open(pos_path) as handle:
        for line in handle:
            counts["lines"] += 1
            fields = line.rstrip("\n").split("\t")
            if fields[COL_NAME] != tf:
                continue
            counts["name"] += 1
            chrom = fields[COL_CHROM]
            if chrom not in MAIN_CHROMS:
                continue
            counts["main_chroms"] += 1
            start, end = int(fields[COL_START]), int(fields[COL_END])
            if not is_contained(regions, chrom, start, end):
                # Separated for the report, since most of these sit entirely
                # outside the active regions and only a few straddle an edge.
                if overlaps(regions, chrom, start, end):
                    counts["straddling"] += 1
                continue
            counts["contained"] += 1
            rows.append((chrom, start, end, fields[COL_STRAND]))

    counts["off_main_chroms"] = counts["name"] - counts["main_chroms"]
    counts["outside_regions"] = (
        counts["main_chroms"] - counts["contained"] - counts["straddling"]
    )

    frame = pd.DataFrame(rows, columns=["chrom", "start", "end", "strand"])
    if motif_length is not None:
        spans = (frame["end"] - frame["start"]).unique()
        if len(spans) != 1 or spans[0] != motif_length:
            raise ValueError(
                f"{tf}: kept spans are {sorted(spans)}, expected only {motif_length}"
            )
    return frame.sort_values(["chrom", "start", "end"]).reset_index(drop=True), counts
