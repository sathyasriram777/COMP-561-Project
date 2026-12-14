"""Stage 4. Candidate pool.

Slides the PWM along the GM12878 active regions, keeps positions whose better
strand reading clears the factor's threshold, and excludes positions lying
within the buffer of any listed site for that factor.

Resolved decisions this stage implements, INSTRUCTIONS.md section 8:
  1. One candidate per scan position, taking the higher scoring strand.
  3. A 10 bp buffer between a candidate motif and any listed site. Listed
     sites are used before the containment filter, since a site outside an
     active region still marks real binding.

GC count is over the feature window, motif plus FLANK each side, matching the
window the features will later cover. A position whose feature window runs off
a chromosome end is dropped here, because its GC count is undefined.
"""

import numpy as np
import pandas as pd

# prereg 6.4
FLANK = 15

# INSTRUCTIONS.md section 8 decision 3
SITE_BUFFER = 10

BASES = "ACGT"
# Row 4 is N. Scoring treats it as A and the mask then discards the window.
CODE = np.full(256, 4, dtype=np.int8)
for _index, _base in enumerate(BASES):
    CODE[ord(_base)] = _index
IS_GC = np.array([0, 1, 1, 0, 0], dtype=np.int8)


def encode_chromosome(fasta, chrom):
    """Uppercased chromosome as base codes, 0 to 3 for ACGT and 4 for anything else."""
    return CODE[np.frombuffer(str(fasta[chrom]).upper().encode(), dtype=np.uint8)]


def scan_sequence(matrix, codes):
    """Per position: best of the two strand readings, which strand, and an N mask.

    Returns (best, is_reverse, has_n), each one entry per window start.
    """
    length = matrix.shape[0]
    windows = len(codes) - length + 1
    if windows <= 0:
        empty = np.empty(0)
        return empty, np.empty(0, dtype=bool), np.empty(0, dtype=bool)

    # Reverse strand reading: flip position order and complement each base,
    # which for ACGT indices is a reversal of the column order.
    reverse_matrix = matrix[::-1, ::-1]
    forward = np.zeros(windows)
    reverse = np.zeros(windows)
    has_n = np.zeros(windows, dtype=bool)
    for offset in range(length):
        column = codes[offset : offset + windows]
        has_n |= column == 4
        safe = np.where(column == 4, 0, column)
        forward += matrix[offset][safe]
        reverse += reverse_matrix[offset][safe]
    is_reverse = reverse > forward
    return np.maximum(forward, reverse), is_reverse, has_n


def blocked_by_sites(starts, motif_length, site_starts, site_ends, buffer=SITE_BUFFER):
    """True where a candidate motif, expanded by buffer, touches a listed site."""
    if len(starts) == 0 or len(site_starts) == 0:
        return np.zeros(len(starts), dtype=bool)
    low = starts - buffer
    high = starts + motif_length + buffer
    index = np.searchsorted(site_starts, high) - 1
    blocked = np.zeros(len(starts), dtype=bool)
    # Listed sites of one factor have a single span, so at most a few can
    # start before `high`. Three probes cover overlapping listed entries.
    for shift in range(3):
        probe = index - shift
        valid = probe >= 0
        blocked |= valid & (site_ends[np.where(valid, probe, 0)] > low)
    return blocked


def gc_counts(codes, starts, motif_length, flank=FLANK):
    """GC count over the feature window. -1 where the window leaves the chromosome."""
    width = motif_length + 2 * flank
    out = np.full(len(starts), -1, dtype=np.int32)
    for position, start in enumerate(starts):
        low = start - flank
        if low < 0 or low + width > len(codes):
            continue
        out[position] = int(IS_GC[codes[low : low + width]].sum())
    return out


def build_pool(matrix, fasta, regions, threshold, listed_sites, buffer=SITE_BUFFER):
    """Return (DataFrame, counts) of candidates for one factor.

    listed_sites: {chrom: (site_starts, site_ends)}, sorted by start.
    DataFrame columns: chrom, start, end, strand, pwm_score, gc_count.
    counts carries the funnel, which the report needs.
    """
    motif_length = matrix.shape[0]
    frames = []
    counts = {
        "scanned": 0,
        "above_threshold": 0,
        "blocked_by_site": 0,
        "window_off_chromosome": 0,
        "candidates": 0,
    }

    for chrom in sorted(regions):
        codes = encode_chromosome(fasta, chrom)
        region_starts, region_ends = regions[chrom]
        hit_starts = []
        hit_scores = []
        hit_reverse = []
        for region_start, region_end in zip(region_starts, region_ends):
            best, is_reverse, has_n = scan_sequence(
                matrix, codes[region_start:region_end]
            )
            if best.size == 0:
                continue
            counts["scanned"] += int((~has_n).sum())
            keep = (best >= threshold) & ~has_n
            if keep.any():
                hit_starts.append(np.flatnonzero(keep) + region_start)
                hit_scores.append(best[keep])
                hit_reverse.append(is_reverse[keep])
        if not hit_starts:
            continue

        starts = np.concatenate(hit_starts)
        scores = np.concatenate(hit_scores)
        reverse = np.concatenate(hit_reverse)
        counts["above_threshold"] += len(starts)

        site_starts, site_ends = listed_sites.get(
            chrom, (np.empty(0, dtype=int), np.empty(0, dtype=int))
        )
        blocked = blocked_by_sites(
            starts, motif_length, site_starts, site_ends, buffer
        )
        counts["blocked_by_site"] += int(blocked.sum())
        starts, scores, reverse = starts[~blocked], scores[~blocked], reverse[~blocked]

        gc = gc_counts(codes, starts, motif_length)
        usable = gc >= 0
        counts["window_off_chromosome"] += int((~usable).sum())

        frames.append(
            pd.DataFrame(
                {
                    "chrom": chrom,
                    "start": starts[usable],
                    "end": starts[usable] + motif_length,
                    "strand": np.where(reverse[usable], "-", "+"),
                    "pwm_score": scores[usable],
                    "gc_count": gc[usable],
                }
            )
        )

    pool = (
        pd.concat(frames, ignore_index=True)
        if frames
        else pd.DataFrame(
            columns=["chrom", "start", "end", "strand", "pwm_score", "gc_count"]
        )
    )
    counts["candidates"] = len(pool)
    return pool, counts


def load_listed_sites(pos_path, tf):
    """{chrom: (starts, ends)} for one factor, every listed site, sorted by start.

    No containment or chromosome filter: a site outside an active region, or on
    a contig we do not model, still marks real binding and still blocks.
    """
    by_chrom = {}
    with open(pos_path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[4] != tf:
                continue
            by_chrom.setdefault(fields[1], []).append(
                (int(fields[2]), int(fields[3]))
            )
    return {
        chrom: (
            np.array([s for s, _ in sorted(spans)]),
            np.array([e for _, e in sorted(spans)]),
        )
        for chrom, spans in by_chrom.items()
    }
