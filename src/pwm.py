"""Stage 1. PWM construction.

Reads factorbookMotifPwm.txt and converts the frequency matrices to log2 odds
against the GM12878 active region background.

Parameters are fixed in PREREGISTRATION.md and must not be changed here:
  pseudocount 0.01 applied as (f + 0.01) / (1 + 0.04)   prereg 6.1
  q(A) = q(T) = 0.24, q(C) = q(G) = 0.26                prereg 6.2

Matrices are returned as L by 4 arrays with columns in A, C, G, T order. That
order is the file's own, verified against AP1's TGACTCA consensus.
"""

import numpy as np

BASES = "ACGT"

# prereg 6.1
PSEUDOCOUNT = 0.01

# prereg 6.2, in BASES order
BACKGROUND = np.array([0.24, 0.26, 0.26, 0.24])

# Positions sum to 1.0 only to about 1e-6 in the source file, so the parse
# check allows that much drift. The pseudocount is applied to the values as
# written, without renormalising, to match the prereg formula exactly.
SUM_TOLERANCE = 1e-3


def load_pwms(path):
    """Return {motif_name: L by 4 array of frequencies} in A, C, G, T order."""
    pwms = {}
    with open(path) as handle:
        for lineno, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 6:
                raise ValueError(
                    f"{path} line {lineno}: expected 6 columns, got {len(fields)}"
                )
            name = fields[0]
            length = int(fields[1])
            # Each list carries a trailing comma, hence the strip.
            columns = [
                [float(value) for value in field.strip(",").split(",")]
                for field in fields[2:6]
            ]
            for base, column in zip(BASES, columns):
                if len(column) != length:
                    raise ValueError(
                        f"{path} line {lineno} ({name}): {base} list has "
                        f"{len(column)} values, column 2 says {length}"
                    )
            freqs = np.array(columns).T  # L by 4
            drift = np.abs(freqs.sum(axis=1) - 1.0)
            if drift.max() > SUM_TOLERANCE:
                worst = int(drift.argmax())
                raise ValueError(
                    f"{path} line {lineno} ({name}): position {worst} sums to "
                    f"{freqs[worst].sum():.6f}, not 1.0"
                )
            if name in pwms:
                raise ValueError(f"{path} line {lineno}: duplicate name {name}")
            pwms[name] = freqs
    return pwms


def log_odds(freqs):
    """Convert an L by 4 frequency matrix to log2 odds against BACKGROUND."""
    probs = (freqs + PSEUDOCOUNT) / (1 + 4 * PSEUDOCOUNT)
    return np.log2(probs / BACKGROUND)


def load_log_odds(path):
    """Return {motif_name: L by 4 array of log2 odds scores}."""
    return {name: log_odds(freqs) for name, freqs in load_pwms(path).items()}


def consensus(matrix):
    """Highest scoring base at each position, as a string."""
    return "".join(BASES[i] for i in matrix.argmax(axis=1))
