import numpy as np

from ._common import _check_same_length, _to_1d_array


def mae(y_true, y_pred) -> float:
    yt = _to_1d_array(y_true, name="y_true", dtype=float)
    yp = _to_1d_array(y_pred, name="y_pred", dtype=float)
    _check_same_length(yt, yp)
    return float(np.mean(np.abs(yt - yp)))


def mse(y_true, y_pred) -> float:
    yt = _to_1d_array(y_true, name="y_true", dtype=float)
    yp = _to_1d_array(y_pred, name="y_pred", dtype=float)
    _check_same_length(yt, yp)
    return float(np.mean((yt - yp) ** 2))


def rmse(y_true, y_pred) -> float:
    return float(np.sqrt(mse(y_true, y_pred)))


def r2_score(y_true, y_pred) -> float:
    yt = _to_1d_array(y_true, name="y_true", dtype=float)
    yp = _to_1d_array(y_pred, name="y_pred", dtype=float)
    _check_same_length(yt, yp)

    ss_res = np.sum((yt - yp) ** 2)
    ss_tot = np.sum((yt - np.mean(yt)) ** 2)
    if ss_tot == 0:
        raise ValueError("r2_score is undefined when y_true is constant")
    return float(1 - ss_res / ss_tot)


def mape(y_true, y_pred, *, epsilon: float = 1e-12) -> float:
    """Mean absolute percentage error in [0, +inf)."""
    if not np.isfinite(epsilon) or epsilon <= 0:
        raise ValueError("epsilon must be positive and finite")
    yt = _to_1d_array(y_true, name="y_true", dtype=float)
    yp = _to_1d_array(y_pred, name="y_pred", dtype=float)
    _check_same_length(yt, yp)

    denom = np.maximum(np.abs(yt), epsilon)
    return float(np.mean(np.abs((yt - yp) / denom)))


def pearsonr(y_true, y_pred) -> float:
    yt = _to_1d_array(y_true, name="y_true", dtype=float)
    yp = _to_1d_array(y_pred, name="y_pred", dtype=float)
    _check_same_length(yt, yp)

    def normalized(values):
        if np.all(values == values[0]):
            raise ValueError("pearsonr is undefined when one input is constant")
        scaled = values / np.max(np.abs(values))
        centered = scaled - scaled.mean()
        return centered / np.linalg.norm(centered)

    return float(np.clip(normalized(yt) @ normalized(yp), -1, 1))


def _rankdata(x: np.ndarray) -> np.ndarray:
    """Rank data with average rank for ties (1-based ranks)."""
    order = np.argsort(x)
    ranks = np.empty_like(x, dtype=float)

    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[order[j + 1]] == x[order[i]]:
            j += 1
        avg_rank = (i + j + 2) / 2.0
        ranks[order[i : j + 1]] = avg_rank
        i = j + 1
    return ranks


def spearmanr(y_true, y_pred) -> float:
    yt = _to_1d_array(y_true, name="y_true", dtype=float)
    yp = _to_1d_array(y_pred, name="y_pred", dtype=float)
    _check_same_length(yt, yp)

    return pearsonr(_rankdata(yt), _rankdata(yp))


def evaluate_regression(y_true, y_pred) -> dict[str, float]:
    """Common regression metrics."""
    return {
        "mae": mae(y_true, y_pred),
        "mse": mse(y_true, y_pred),
        "rmse": rmse(y_true, y_pred),
        "r2": r2_score(y_true, y_pred),
        "mape": mape(y_true, y_pred),
        "pearsonr": pearsonr(y_true, y_pred),
        "spearmanr": spearmanr(y_true, y_pred),
    }
