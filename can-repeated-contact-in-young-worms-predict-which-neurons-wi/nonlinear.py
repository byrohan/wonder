"""Refit the three contact comparisons using grouped, nested tree boosting."""
from itertools import product
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import average_precision_score
from sklearn.preprocessing import OrdinalEncoder
from threadpoolctl import threadpool_limits

from analyze import save_table
from cohort import make_cohort
from fetch import ROOT, fetch
from models import CAT, EARLY, LATER, SEED, split_rows
from uncertainty import bootstrap_predictions

GRID = list(product((7, 15), (60, 120)))


def encode(frame, numeric, splits):
    folds = []
    for train, test in splits:
        enc = ColumnTransformer([
            ("numeric", "passthrough", numeric),
            ("nominal", OrdinalEncoder(handle_unknown="use_encoded_value", unknown_value=-1), CAT)
        ])
        x = enc.fit_transform(frame.iloc[train])
        z = enc.transform(frame.iloc[test])
        folds.append((train, test, x, z))
    return folds


def estimator(leaves, iterations, numeric):
    return HistGradientBoostingClassifier(
        max_leaf_nodes=leaves, max_iter=iterations, learning_rate=0.07, l2_regularization=2,
        min_samples_leaf=25, categorical_features=[False]*len(numeric) + [True]*len(CAT),
        early_stopping=False, random_state=SEED
    )


def predict(frame, y, numeric, outer):
    probabilities = np.full(len(frame), np.nan)
    traces = []
    for k, (train, test) in enumerate(outer):
        training = frame.iloc[train]
        local = split_rows(training, 4, SEED + 101 + k)
        inner = encode(training, numeric, local)
        choices = []
        for leaves, iterations in GRID:
            ap = []
            for ti, vi, x, z in inner:
                fit = estimator(leaves, iterations, numeric).fit(x, y[train[ti]])
                ap.append(average_precision_score(y[train[vi]], fit.predict_proba(z)[:, 1]))
            choices.append(np.mean(ap))
        leaves, iterations = GRID[int(np.argmax(choices))]
        ot, ov, x, z = encode(frame, numeric, [(train, test)])[0]
        model = estimator(leaves, iterations, numeric).fit(x, y[ot])
        probabilities[ov] = model.predict_proba(z)[:, 1]
        traces.append(dict(fold=k, leaves=leaves, iterations=iterations, inner_AP=max(choices)))
    assert np.isfinite(probabilities).all()
    return probabilities, traces


def main():
    fetch()
    out = ROOT / "results"
    f, _ = make_cohort()
    area = pd.read_csv(out / "area-predictions.csv.gz", usecols=["pre", "post", "log_mean_area"])
    n2u = pd.read_csv(out / "n2u-labels.csv.gz")
    for table in (area, n2u):
        assert f[["pre", "post"]].equals(table[["pre", "post"]])
    f["log_mean_area"] = area.log_mean_area
    outer = split_rows(f, 5, SEED)
    predictions = f[["pre", "post"]].copy()
    rows, tuning = [], []
    for threshold in (1, 2):
        training_y = f[f"y{threshold}"].to_numpy()
        for horizon, cols in [("early", EARLY), ("matched", EARLY + LATER)]:
            scores = {}
            for key, additional in [("base", []), ("count", ["contact_count"]), ("area", ["log_mean_area"]),
                                    ("both", ["log_mean_area", "contact_count"])]:
                scores[key], params = predict(f, training_y, cols + additional, outer)
                predictions[f"p_{horizon}_{key}_{threshold}"] = scores[key]
                tuning.extend(dict(threshold=threshold, horizon=horizon, features=key, **s) for s in params)
                print("Fitted", threshold, horizon, key, flush=True)
            targets = {"D7_and_D8": training_y}
            for name in ("Cook_N2U", "White_Durbin_N2U"):
                targets[name] = (n2u[name] >= threshold).astype(int).to_numpy()
            for target, y in targets.items():
                ap = {k: average_precision_score(y, v) for k, v in scores.items()}
                draws = bootstrap_predictions(f, y, list(scores.values()), 4000, SEED+13)
                keys = list(scores)
                for first, second in (("base", "count"), ("base", "area"), ("count", "area"), ("area", "both")):
                    lo, hi = np.quantile(draws[:, keys.index(second)]-draws[:, keys.index(first)], [.025, .975])
                    rows.append(dict(target=target, threshold=threshold, horizon=horizon, first=first, second=second,
                                     first_AP=ap[first], second_AP=ap[second], delta_AP=ap[second]-ap[first], lo95=lo, hi95=hi))
    save_table(pd.DataFrame(rows), out / "boosting-comparisons.csv")
    save_table(predictions, out / "boosting-predictions.csv.gz")
    save_table(pd.DataFrame(tuning), out / "boosting-tuning.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
