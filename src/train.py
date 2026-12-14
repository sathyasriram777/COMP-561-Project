"""Stage 9. Training and evaluation.

Five folds of whole chromosomes, the same assignment for every factor and
every model. Train on four, predict the held out one, pool every held out
prediction, then compute AUPRC and AUROC once over the pooled predictions.

Per fold metrics are not averaged, prereg 6.8.

Classifier: XGBoost with default hyperparameters, n_jobs=1, random_state=561,
prereg 7. No tuning of any kind.

Standardisation uses training fold statistics only, applied to the held out
fold, never statistics computed over the whole dataset.
"""

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score
from xgboost import XGBClassifier

from features import standardise

# prereg 6.11 and 7
SEED = 561

KEY_COLUMNS = ("site_id", "label", "pair_id", "fold")


def feature_columns(frame):
    return [column for column in frame.columns if column not in KEY_COLUMNS]


def run_cv(frame, seed=SEED):
    """Pooled held out predictions, one per row, in the frame's own row order."""
    columns = feature_columns(frame)
    values = frame[columns].to_numpy(dtype=float)
    labels = frame["label"].to_numpy(dtype=int)
    folds = frame["fold"].to_numpy(dtype=int)

    predictions = np.full(len(frame), np.nan)
    for fold in sorted(set(folds)):
        test = folds == fold
        train = ~test
        train_x, test_x = standardise(values[train], values[test])
        model = XGBClassifier(n_jobs=1, random_state=seed)
        model.fit(train_x, labels[train])
        predictions[test] = model.predict_proba(test_x)[:, 1]

    if np.isnan(predictions).any():
        raise ValueError("some rows received no held out prediction")
    return predictions


def evaluate(labels, predictions):
    return {
        "auprc": float(average_precision_score(labels, predictions)),
        "auroc": float(roc_auc_score(labels, predictions)),
        "prevalence": float(np.mean(labels)),
    }
