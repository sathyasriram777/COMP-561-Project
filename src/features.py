"""Stage 8. Feature tables.

Trims the padding, then builds four tables over the same rows and labels,
differing only in features: A pwm, B classic, C deep, D one hot. Prereg 6.8.
"""

import numpy as np
import pandas as pd

FLANK = 15
PADDING = 7
N_FOLDS = 5
BASES = "ACGT"
BASE_FEATURES = ("MGW", "ProT")
STEP_FEATURES = ("Roll", "HelT")


def window_width(motif_length):
    """Feature window in base pairs, motif plus flanks."""
    return motif_length + 2 * FLANK


def trim(array, motif_length, per_step):
    """Drop the padding columns, leaving only feature window positions.

    per_step keeps the width - 1 steps between base pairs instead of the width
    base pairs themselves. MGW and ProT are per base pair, Roll and HelT per step.
    """
    width = window_width(motif_length)
    keep = width - 1 if per_step else width
    # Padding sits on each side of base pair and step features alike, so both
    # arrive 2 * PADDING wider than the window: 59 base pairs and 58 steps at L = 15.
    expected = keep + 2 * PADDING
    if array.shape[1] != expected:
        raise ValueError(
            f"expected {expected} columns before trimming, got {array.shape[1]}"
        )
    return array[:, PADDING : PADDING + keep]


def load_classic(directory, motif_length):
    """{feature: trimmed array} from the R output. Raises if any NA survives."""
    out = {}
    for feature in BASE_FEATURES + STEP_FEATURES:
        frame = pd.read_csv(f"{directory}/{feature}.csv")
        trimmed = trim(
            frame.to_numpy(dtype=float), motif_length, feature in STEP_FEATURES
        )
        if np.isnan(trimmed).any():
            raise ValueError(
                f"{feature}: NA inside the feature window, padding did not absorb it"
            )
        out[feature] = trimmed
    return out


def load_deep(directory, motif_length):
    """{feature: trimmed array} from the deepDNAshape output."""
    out = {}
    for feature in BASE_FEATURES + STEP_FEATURES:
        rows = []
        with open(f"{directory}/deep_{feature}.txt") as handle:
            for line in handle:
                if line.strip():
                    rows.append([float(value) for value in line.split()])
        array = np.array(rows, dtype=float)
        trimmed = trim(array, motif_length, feature in STEP_FEATURES)
        if np.isnan(trimmed).any():
            raise ValueError(f"deep {feature}: unexpected NA in the feature window")
        out[feature] = trimmed
    return out


def read_fasta(path):
    """(names, sequences) in file order."""
    names, sequences = [], []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                names.append(line[1:])
            elif line:
                sequences.append(line)
    return names, sequences


def one_hot(sequences, motif_length):
    """4 columns per feature window base pair, in A, C, G, T order."""
    width = window_width(motif_length)
    out = np.zeros((len(sequences), 4 * width), dtype=float)
    for row, sequence in enumerate(sequences):
        window = sequence[PADDING : PADDING + width]
        if len(window) != width:
            raise ValueError(f"row {row}: window is {len(window)} bp, expected {width}")
        for position, base in enumerate(window):
            out[row, 4 * position + BASES.index(base)] = 1.0
    return out


def shape_block(shapes, motif_length):
    """Concatenate the four features in a fixed order, with column names."""
    blocks, names = [], []
    for feature in BASE_FEATURES + STEP_FEATURES:
        array = shapes[feature]
        blocks.append(array)
        names.extend(f"{feature}_{index}" for index in range(array.shape[1]))
    return np.hstack(blocks), names


def build_tables(pairs, sequences, classic, deep, motif_length):
    """Return {model: DataFrame} plus labels and pair ids, all sharing row order."""
    pwm = pairs["pwm_score"].to_numpy(dtype=float).reshape(-1, 1)

    classic_block, classic_names = shape_block(classic, motif_length)
    deep_block, deep_names = shape_block(deep, motif_length)
    hot = one_hot(sequences, motif_length)
    hot_names = [
        f"seq_{position}_{base}"
        for position in range(window_width(motif_length))
        for base in BASES
    ]

    tables = {
        "A": pd.DataFrame(pwm, columns=["pwm_score"]),
        "B": pd.DataFrame(
            np.hstack([pwm, classic_block]), columns=["pwm_score"] + classic_names
        ),
        "C": pd.DataFrame(
            np.hstack([pwm, deep_block]), columns=["pwm_score"] + deep_names
        ),
        "D": pd.DataFrame(np.hstack([pwm, hot]), columns=["pwm_score"] + hot_names),
    }
    for name, table in tables.items():
        if len(table) != len(pairs):
            raise ValueError(f"model {name}: {len(table)} rows against {len(pairs)}")
    return tables


def write_tables(tables, pairs, fold_of_chrom, directory):
    """Write features_<model>.csv, one per model, into directory.

    Keys come first so no feature table can be read apart from its labels:
    site_id, label, pair_id, fold, then features, in windows.fa row order.
    """
    keys = pd.DataFrame(
        {
            "site_id": pairs["site_id"].to_numpy(),
            "label": pairs["label"].to_numpy(),
            "pair_id": pairs["pair_id"].to_numpy(),
            "fold": pairs["chrom"].map(fold_of_chrom).to_numpy(),
        }
    )
    written = {}
    for model, table in sorted(tables.items()):
        path = f"{directory}/features_{model}.csv"
        pd.concat([keys, table.reset_index(drop=True)], axis=1).to_csv(
            path, index=False
        )
        written[model] = (path, table.shape[1])
    return written


def assign_folds(regions, n_folds=N_FOLDS):
    """{chrom: fold}. Largest active region total first, into the smallest fold.

    Descending order is what makes the greedy placement balance.
    """
    totals = {
        chrom: int(sum(end - start for start, end in zip(*bounds)))
        for chrom, bounds in regions.items()
    }
    loads = [0] * n_folds
    assignment = {}
    for chrom in sorted(totals, key=lambda c: (-totals[c], c)):
        fold = int(np.argmin(loads))
        assignment[chrom] = fold
        loads[fold] += totals[chrom]
    return assignment, loads


def standardise(train, test):
    """Standardise test by train statistics. Zero variance columns become zeros."""
    mean = train.mean(axis=0)
    sd = train.std(axis=0, ddof=0)
    safe = np.where(sd > 0, sd, 1.0)
    out_train = (train - mean) / safe
    out_test = (test - mean) / safe
    constant = sd == 0
    out_train[:, constant] = 0.0
    out_test[:, constant] = 0.0
    return out_train, out_test
