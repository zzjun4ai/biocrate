import numpy as np


def evaluate_retrieval(y_true, y_score, *, k: int = 10) -> dict[str, float]:
    """Macro-average multi-positive retrieval across rows (queries).

    Columns are candidates in tie-breaking order. MRR and MAP use the full
    ranking. Hit rate and recall use at most k candidates per query.
    """
    labels = np.asarray(y_true)
    scores = np.asarray(y_score, dtype=float)
    if scores.ndim != 2 or not scores.size or labels.shape != scores.shape:
        raise ValueError("Expected nonempty query-by-candidate matrices of equal shape")
    if not isinstance(k, int) or isinstance(k, bool) or k < 1:
        raise ValueError("k must be a positive integer")
    if not np.isfinite(scores).all() or not np.isin(labels, [0, 1]).all():
        raise ValueError("Expected finite scores and binary relevance labels")
    totals = np.zeros(4)
    for row, score in zip(labels, scores):
        ranks = np.flatnonzero(row[np.argsort(-score, kind="stable")]) + 1
        if not ranks.size:
            raise ValueError("Each query must have at least one relevant candidate")
        hits = np.count_nonzero(ranks <= k)
        ap = np.mean(np.arange(1, ranks.size + 1) / ranks)
        totals += (hits > 0, hits / ranks.size, 1 / ranks[0], ap)
    names = (f"hit_rate@{k}", f"recall@{k}", "mrr", "map")
    return dict(zip(names, (totals / len(scores)).tolist()))
