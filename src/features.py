"""Stage 8. Feature tables.

Trims the 7 bp padding from both shape tools' output, then assembles four
tables over the same rows, labels and pair_id. Only the feature columns differ.

  A  pwm_score                                  1 column
  B  pwm_score plus classic shape               1 + 4(L+30) - 2
  C  pwm_score plus Deep DNAshape               1 + 4(L+30) - 2
  D  pwm_score plus one hot sequence            1 + 4(L+30)

MGW and ProT are defined at each base pair, Roll and HelT at each step between
base pairs, which is where the minus 2 comes from.

Folds are whole chromosomes, sorted by total active region bp and placed into
the smallest fold so far. The same assignment is used for every factor and
every model, prereg 6.8.

Standardisation uses training fold statistics only, never statistics computed
over the whole dataset.
"""

import numpy as np
import pandas as pd

# prereg 6.4 and 6.5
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

    per_step=False keeps the window_width base pair positions.
    per_step=True keeps the window_width - 1 steps between them.
    """
    width = window_width(motif_length)
    keep = width - 1 if per_step else width
    # The padded window has PADDING columns of context on each side, for base
    # pair and step features alike: 59 base pairs and 58 steps for L = 15.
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

    Each file is self contained: site_id, label, pair_id and fold come first,
    then that model's feature columns, in the same row order as windows.fa.
    Carrying the keys in every file means a feature table can never be read
    apart from its labels.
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

    Descending order is what makes the greedy placement balance. Ascending
    would leave the largest chromosome to land last and unbalance the folds.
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
