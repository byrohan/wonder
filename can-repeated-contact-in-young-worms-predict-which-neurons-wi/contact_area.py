"""Separate contact magnitude and recurrence in the five post-hatch larvae."""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from cohort import make_cohort, membrane_contacts
from fetch import ROOT, fetch
from models import EARLY, LATER, SEED, nested_scores, split_rows
from uncertainty import bootstrap_predictions


FEATURES = {
    "base": [],
    "any": ["contact_count"],
    "large": ["large_count"],
    "mean_area": ["log_mean_area"],
    "mean_log": ["mean_log_area"],
    "relative": ["log_mean_share"],
    "mean_plus_any": ["log_mean_area", "contact_count"],
    "mean_plus_large": ["log_mean_area", "large_count"],
    "mean_plus_spread": ["log_mean_area", "spread"],
}
CONTRASTS = [
    ("base", "any"), ("base", "large"), ("base", "mean_area"),
    ("base", "mean_log"), ("base", "relative"), ("any", "mean_area"),
    ("mean_area", "mean_plus_any"), ("mean_area", "mean_plus_large"),
    ("mean_area", "mean_plus_spread")
]


def derive_area(frame):
    areas = frame[[f"area{i}" for i in range(2, 7)]].to_numpy() / 1e6
    frame["large_count"] = (areas > 0.1).sum(axis=1)
    frame["log_mean_area"] = np.log1p(areas.mean(axis=1) / 0.01)
    frame["mean_log_area"] = np.log1p(areas / 0.01).mean(axis=1)
    # Effective number of stages with contact: 1 for a single nonzero stage,
    # 5 for five identical positive areas, and 0 for an all-zero history.
    sums = areas.sum(axis=1)
    sums_squared = np.square(areas).sum(axis=1)
    frame["spread"] = np.divide(sums**2, sums_squared, out=np.zeros(len(frame)), where=sums_squared > 0)
    assert frame.spread.between(0, 5.0000001).all()
    names = sorted(set(frame.pre) | set(frame.post))
    fractions = []
    for stage in range(2, 7):
        mat = membrane_contacts(stage).loc[names, names].copy()
        totals = mat.sum(axis=1) - pd.Series(np.diag(mat), index=names)
        scale = np.sqrt(frame.pre.map(totals) * frame.post.map(totals))
        assert (scale > 0).all()
        fractions.append(frame[f"area{stage}"] / scale)
    frame["log_mean_share"] = np.log1p(1e4 * np.mean(fractions, axis=0))
    return frame


def main():
    fetch()
    out = ROOT / "results"
    frame, _ = make_cohort()
    f = derive_area(frame)
    original = pd.read_csv(out / "pairs.csv.gz")
    n2u = pd.read_csv(out / "n2u-labels.csv.gz")
    for previous in (original, n2u):
        assert previous[["pre", "post"]].equals(f[["pre", "post"]])
    outer = split_rows(f, 5, SEED)
    predictions = f[["pre", "post", "large_count", "log_mean_area", "mean_log_area", "log_mean_share", "spread"]].copy()
    rows = []
    for threshold in (1, 2):
        y_train = f[f"y{threshold}"].to_numpy()
        for horizon, baseline in [("early", EARLY), ("matched", EARLY + LATER)]:
            scores = {}
            for key, extra in FEATURES.items():
                if key in ("base", "any"):
                    method = "base" if key == "base" else "contact"
                    scores[key] = original[f"p_{horizon}_{method}_{threshold}"].to_numpy()
                else:
                    scores[key], _ = nested_scores(f, y_train, baseline + extra, outer, SEED)
                predictions[f"p_{horizon}_{key}_{threshold}"] = scores[key]
            targets = {"D7_and_D8": y_train}
            for annotation in ("Cook_N2U", "White_Durbin_N2U"):
                targets[annotation] = (n2u[annotation] >= threshold).astype(int).to_numpy()
            keys = list(scores)
            for target, y in targets.items():
                ap = {key: average_precision_score(y, s) for key, s in scores.items()}
                draws = bootstrap_predictions(f, y, list(scores.values()), 4000, SEED + 13)
                for first, second in CONTRASTS:
                    delta = draws[:, keys.index(second)] - draws[:, keys.index(first)]
                    low, high = np.quantile(delta, [.025, .975])
                    rows.append(dict(target=target, baseline=horizon, threshold=threshold,
                                     first=first, second=second, first_AP=ap[first], second_AP=ap[second],
                                     delta_AP=ap[second] - ap[first], lo95=low, hi95=high))
            print("Evaluated", horizon, threshold, flush=True)
    save_table(predictions, out / "area-predictions.csv.gz")
    save_table(pd.DataFrame(rows), out / "area-comparisons.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
