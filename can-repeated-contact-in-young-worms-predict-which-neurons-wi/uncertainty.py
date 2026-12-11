"""Paired endpoint-family bootstrap of fixed out-of-fold average precision."""
import numpy as np


class WeightedAP:
    """Sort scores once and evaluate the final precision at each tied score."""
    def __init__(self, y, scores):
        self.order = np.argsort(-np.asarray(scores), kind="stable")
        sorted_scores = np.asarray(scores)[self.order]
        self.y = np.asarray(y)[self.order]
        self.ends = np.flatnonzero(np.r_[sorted_scores[:-1] != sorted_scores[1:], True])

    def __call__(self, weights):
        w = weights[self.order]
        positives = np.cumsum(w * self.y)[self.ends]
        if positives[-1] == 0:
            return np.nan
        total = np.cumsum(w)[self.ends]
        precision = np.divide(positives, total, out=np.zeros(len(total)), where=total > 0)
        return np.dot(np.diff(positives, prepend=0), precision) / positives[-1]


def family_indices(frame):
    names = sorted(set(frame.family_pre) | set(frame.family_post))
    code = {name: i for i, name in enumerate(names)}
    return names, frame.family_pre.map(code).to_numpy(), frame.family_post.map(code).to_numpy()


def bootstrap_predictions(frame, y, scores, draws, seed):
    names, a, b = family_indices(frame)
    size = len(names)
    methods = [WeightedAP(y, score) for score in scores]
    rng = np.random.default_rng(seed)
    result = np.empty((draws, len(methods)))
    for r in range(draws):
        copies = rng.multinomial(size, np.full(size, 1 / size))
        # A within-family edge belongs once to each sampled copy of that family.
        weights = copies[a] * np.where(a == b, 1, copies[b])
        result[r] = [method(weights) for method in methods]
    return result
