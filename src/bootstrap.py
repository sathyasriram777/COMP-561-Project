"""Stage 10. Paired bootstrap over stored predictions.

10,000 resamples, pairs resampled rather than rows, so the matching survives
and the same resample scores both models in a comparison. No refitting: the
held out predictions from stage 9 are resampled, prereg 6.9.

Reported per comparison:
  the 2.5th and 97.5th percentiles of the difference
  the Bonferroni corrected percentiles at 0.05 / 6, which is 0.4167 and 99.5833
  a p-value, twice the fraction of resamples on the wrong side of zero

0.05 / 6 is 2 primary comparisons by 3 modelled factors, prereg section 8.
Supporting comparisons such as C against D are read as evidence and not
corrected, but their corrected interval is printed for completeness.
"""

import numpy as np
from sklearn.metrics import average_precision_score

# prereg 6.9, 6.11 and section 8
N_RESAMPLES = 10_000
SEED = 561
ALPHA = 0.05
N_TESTS = 6


def pair_index(pair_ids):
    """{pair_id: row positions} and the pair id list, in a fixed order."""
    order = {}
    for position, pair in enumerate(pair_ids):
        order.setdefault(pair, []).append(position)
    pairs = sorted(order)
    return pairs, [np.array(order[pair]) for pair in pairs]


def resample_differences(labels, predictions, pair_ids, comparisons,
                         n_resamples=N_RESAMPLES, seed=SEED):
    """{comparison: array of differences} over n_resamples paired resamples."""
    pairs, rows = pair_index(pair_ids)
    rng = np.random.default_rng(seed)
    models = sorted({model for pair in comparisons for model in pair})

    out = {comparison: np.empty(n_resamples) for comparison in comparisons}
    for draw in range(n_resamples):
        picked = rng.integers(len(pairs), size=len(pairs))
        index = np.concatenate([rows[i] for i in picked])
        y = labels[index]
        scores = {model: average_precision_score(y, predictions[model][index])
                  for model in models}
        for comparison in comparisons:
            first, second = comparison
            out[comparison][draw] = scores[first] - scores[second]
    return out


def summarise(differences, observed):
    """Percentiles, corrected percentiles and a p-value for one comparison."""
    low, high = np.percentile(differences, [2.5, 97.5])
    corrected = 100 * ALPHA / N_TESTS / 2
    low_c, high_c = np.percentile(differences, [corrected, 100 - corrected])
    wrong_side = int(
        (differences <= 0).sum() if observed > 0 else (differences >= 0).sum()
    )
    total = len(differences)
    # With no resample on the wrong side the p-value is not zero, it is below
    # the smallest value this many resamples can resolve. Report that floor and
    # flag it, so a literal 0.0 never reaches a table.
    is_floor = wrong_side == 0
    p_value = 2.0 / total if is_floor else min(1.0, 2.0 * wrong_side / total)
    return {
        "observed": float(observed),
        "ci_low": float(low),
        "ci_high": float(high),
        "ci_low_corrected": float(low_c),
        "ci_high_corrected": float(high_c),
        "p_value": float(p_value),
        "p_value_is_floor": is_floor,
        "resamples_wrong_side": wrong_side,
        "n_resamples": total,
    }
