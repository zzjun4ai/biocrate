import numpy as np

from ._common import _check_same_length, _to_1d_array


def _binary_confusion(y_true, y_pred) -> tuple[int, int, int, int]:
    """Return (tn, fp, fn, tp) for binary labels in {0, 1}."""
    yt = _to_1d_array(y_true, name="y_true")
    yp = _to_1d_array(y_pred, name="y_pred")
    _check_same_length(yt, yp)

    y_values = set(np.unique(yt).tolist())
    p_values = set(np.unique(yp).tolist())
    if not y_values.issubset({0, 1}) or not p_values.issubset({0, 1}):
        raise ValueError("binary metrics only support labels in {0, 1}")

    tp = int(np.sum((yt == 1) & (yp == 1)))
    tn = int(np.sum((yt == 0) & (yp == 0)))
    fp = int(np.sum((yt == 0) & (yp == 1)))
    fn = int(np.sum((yt == 1) & (yp == 0)))
    return tn, fp, fn, tp


def accuracy_score(y_true, y_pred) -> float:
    yt = _to_1d_array(y_true, name="y_true")
    yp = _to_1d_array(y_pred, name="y_pred")
    _check_same_length(yt, yp)
    return float(np.mean(yt == yp))


def precision_score(y_true, y_pred, *, zero_division: float = 0.0) -> float:
    _, fp, _, tp = _binary_confusion(y_true, y_pred)
    denom = tp + fp
    return float(tp / denom) if denom > 0 else float(zero_division)


def recall_score(y_true, y_pred, *, zero_division: float = 0.0) -> float:
    _, _, fn, tp = _binary_confusion(y_true, y_pred)
    denom = tp + fn
    return float(tp / denom) if denom > 0 else float(zero_division)


def specificity_score(y_true, y_pred, *, zero_division: float = 0.0) -> float:
    tn, fp, _, _ = _binary_confusion(y_true, y_pred)
    denom = tn + fp
    return float(tn / denom) if denom > 0 else float(zero_division)


def f1_score(y_true, y_pred, *, zero_division: float = 0.0) -> float:
    _, fp, fn, tp = _binary_confusion(y_true, y_pred)
    denom = 2 * tp + fp + fn
    return float(2 * tp / denom) if denom > 0 else float(zero_division)


def _binary_curve(y_true, y_score):
    """Cumulative counts at distinct score thresholds, grouping all ties."""
    yt = _to_1d_array(y_true, name="y_true")
    ys = _to_1d_array(y_score, name="y_score", dtype=float)
    _check_same_length(yt, ys)
    if not np.all(np.isin(yt, [0, 1])):
        raise ValueError("binary metrics only support labels in {0, 1}")
    order = np.argsort(-ys)
    sorted_scores = ys[order]
    thresholds = np.r_[np.flatnonzero(sorted_scores[1:] != sorted_scores[:-1]), len(ys) - 1]
    tps = np.cumsum(yt[order] == 1)[thresholds]
    fps = thresholds + 1 - tps
    return tps, fps


def roc_auc_score(y_true, y_score) -> float:
    """AUC-ROC for binary labels in {0, 1} with continuous prediction scores."""
    tps, fps = _binary_curve(y_true, y_score)
    n_pos, n_neg = tps[-1], fps[-1]
    if n_pos == 0 or n_neg == 0:
        raise ValueError("roc_auc_score is undefined when y_true has only one class")

    tpr = np.concatenate(([0.0], tps / n_pos, [1.0]))
    fpr = np.concatenate(([0.0], fps / n_neg, [1.0]))
    return float(np.sum(np.diff(fpr) * (tpr[1:] + tpr[:-1]) / 2))


def pr_auc_score(y_true, y_score) -> float:
    """Trapezoidal PR area for binary labels, not average precision."""
    tps, fps = _binary_curve(y_true, y_score)
    n_pos = tps[-1]
    if n_pos == 0:
        raise ValueError("pr_auc_score is undefined when there is no positive sample")

    recall = tps / n_pos
    precision = tps / (tps + fps)

    recall = np.concatenate(([0.0], recall, [1.0]))
    precision = np.concatenate(([1.0], precision, [precision[-1]]))
    return float(np.sum(np.diff(recall) * (precision[1:] + precision[:-1]) / 2))


def evaluate_binary_classification(y_true, y_pred, y_score=None) -> dict[str, float]:
    """Common binary classification metrics.

    y_pred is hard label in {0, 1}; y_score is optional probability/logit-like score.
    """
    tn, fp, fn, tp = _binary_confusion(y_true, y_pred)
    precision_denom = tp + fp
    recall_denom = tp + fn
    specificity_denom = tn + fp
    precision = tp / precision_denom if precision_denom > 0 else 0.0
    recall = tp / recall_denom if recall_denom > 0 else 0.0
    f1_denom = precision + recall
    metrics = {
        "accuracy": (tp + tn) / (tp + tn + fp + fn),
        "precision": float(precision),
        "recall": float(recall),
        "specificity": float(tn / specificity_denom) if specificity_denom > 0 else 0.0,
        "f1": float(2 * precision * recall / f1_denom) if f1_denom > 0 else 0.0,
    }
    if y_score is not None:
        metrics["roc_auc"] = roc_auc_score(y_true, y_score)
        metrics["pr_auc"] = pr_auc_score(y_true, y_score)
    return metrics
