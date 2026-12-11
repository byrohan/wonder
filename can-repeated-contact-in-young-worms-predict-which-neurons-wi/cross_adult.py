"""Rotate which adult is omitted from model fitting and tuning."""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from fetch import ROOT
from models import EARLY, LATER, SEED, nested_scores, split_rows
from uncertainty import bootstrap_predictions


def main():
    out = ROOT / "results"
    f = pd.read_csv(out / "pairs.csv.gz")
    n = pd.read_csv(out / "n2u-labels.csv.gz")
    geometry = pd.read_csv(out / "area-predictions.csv.gz")
    for table in (n, geometry):
        assert f[["pre", "post"]].equals(table[["pre", "post"]])
    f["log_mean_area"] = np.log1p(f[[f"area{i}" for i in range(2, 7)]].mean(axis=1) / 10000)
    # Re-extract full-precision primary numeric terms to ensure the reference
    # contrasts can be reproduced without rounding near any regularization tie.
    f["birth_log_area"] = np.log(f.area1)
    for prefix in ("syn", "reverse"):
        f[f"log_{prefix}2"] = np.log1p(f[f"{prefix}2"])
        f[f"log_{prefix}3_6"] = np.log1p(f[[f"{prefix}{i}" for i in range(3, 7)]].sum(axis=1))
    f["log_reverse1"] = np.log1p(f.reverse1)
    for column in ("birth_log_out", "birth_log_in"):
        f[column] = np.log1p(np.rint(np.expm1(f[column])))
    summary = []
    traces = []
    for annotation in ("Cook_N2U", "White_Durbin_N2U"):
        counts = {"D7": f.adult7.to_numpy(), "D8": f.adult8.to_numpy(), "N2U": n[annotation].to_numpy()}
        for heldout in counts:
            train_adults = [a for a in counts if a != heldout]
            training_counts = np.minimum(*(counts[a] for a in train_adults))
            for t in (1, 2):
                f[f"y{t}"] = (training_counts >= t).astype(int)
            outer = split_rows(f, 5, SEED)
            predictions = f[["pre", "post"]].copy()
            for k, (_, indices) in enumerate(outer):
                predictions.loc[indices, "fold"] = k
            predictions["fold"] = predictions.fold.astype(int)
            for t in (1, 2):
                train_y = f[f"y{t}"].to_numpy()
                test_y = (counts[heldout] >= t).astype(int)
                predictions[f"training_label_{t}"] = train_y
                predictions[f"heldout_label_{t}"] = test_y
                for horizon, cols in [("early", EARLY), ("matched", EARLY + LATER)]:
                    scores = {}
                    for name, addition in [("base", []), ("any", ["contact_count"]), ("mean_area", ["log_mean_area"])]:
                        if heldout == "N2U":
                            # This arm was trained and frozen before the experiment.
                            scores[name] = geometry[f"p_{horizon}_{name}_{t}"].to_numpy()
                            assert np.array_equal(f.fold.to_numpy(), predictions.fold.to_numpy())
                        else:
                            scores[name], tune = nested_scores(f, train_y, cols + addition, outer)
                            traces.extend(dict(annotation=annotation, heldout=heldout, threshold=t,
                                               horizon=horizon, features=name, **r) for r in tune)
                        predictions[f"p_{horizon}_{name}_{t}"] = scores[name]
                    ap = {name: average_precision_score(test_y, s) for name, s in scores.items()}
                    draws = bootstrap_predictions(f, test_y, list(scores.values()), 4000, SEED+13)
                    keys = list(scores)
                    for first, second in (("base", "any"), ("base", "mean_area"), ("any", "mean_area")):
                        lo, hi = np.quantile(draws[:, keys.index(second)]-draws[:, keys.index(first)], [.025, .975])
                        summary.append(dict(annotation=annotation, heldout=heldout, train="&".join(train_adults),
                                            horizon=horizon, threshold=t, first=first, second=second,
                                            training_positives=int(train_y.sum()), test_positives=int(test_y.sum()),
                                            first_AP=ap[first], second_AP=ap[second], delta_AP=ap[second]-ap[first],
                                            lo95=lo, hi95=hi))
            save_table(predictions, out / f"cross-{heldout}-{annotation}.csv.gz")
            print("Scored held-out", heldout, annotation, flush=True)
    save_table(pd.DataFrame(summary), out / "cross-adult-evaluation.csv")
    save_table(pd.DataFrame(traces), out / "cross-adult-tuning.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
