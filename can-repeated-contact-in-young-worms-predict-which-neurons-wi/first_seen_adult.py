"""Test later contact area when no forward chemical site is observed in any larva."""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from cohort import make_cohort
from fetch import ROOT, fetch
from models import EARLY, LATER, SEED, nested_scores, split_rows
from uncertainty import bootstrap_predictions


def main():
    fetch()
    out = ROOT / "results"
    frame, _ = make_cohort()
    area = pd.read_csv(out / "area-predictions.csv.gz")
    ext = pd.read_csv(out / "n2u-labels.csv.gz")
    for table in (area, ext):
        assert frame[["pre", "post"]].equals(table[["pre", "post"]])
    forward = frame[[f"syn{i}" for i in range(1, 7)]].sum(axis=1)
    keep = (forward == 0).to_numpy()
    f = frame.loc[keep].reset_index(drop=True)
    f["mean_area"] = np.log1p(f[[f"area{i}" for i in range(2, 7)]].mean(axis=1)/10000)
    outer = split_rows(f, 5, SEED)
    predictions = f[["pre", "post"]].copy()
    rows = []
    for t in (1, 2):
        train_y = f[f"y{t}"].to_numpy()
        targets = {"D7_and_D8": train_y}
        for name in ("Cook_N2U", "White_Durbin_N2U"):
            targets[name] = (ext.loc[keep, name] >= t).astype(int).to_numpy()
        for horizon, features in [("early", EARLY), ("matched", EARLY+LATER)]:
            for method in ("restrict_evaluation", "restrict_training_and_evaluation"):
                scores = {}
                for name, extra in [("base", []), ("any", ["contact_count"]), ("mean_area", ["mean_area"])]:
                    if method == "restrict_evaluation":
                        scores[name] = area.loc[keep, f"p_{horizon}_{name}_{t}"].to_numpy()
                    else:
                        scores[name], _ = nested_scores(f, train_y, features+extra, outer)
                        predictions[f"p_{horizon}_{name}_{t}"] = scores[name]
                for target, y in targets.items():
                    ap = {key: average_precision_score(y, s) for key, s in scores.items()}
                    sims = bootstrap_predictions(f, y, list(scores.values()), 4000, SEED+13)
                    keys = list(scores)
                    for first, second in (("base", "any"), ("base", "mean_area"), ("any", "mean_area")):
                        delta = sims[:, keys.index(second)]-sims[:, keys.index(first)]
                        lo, hi = np.nanquantile(delta, [.025, .975])
                        rows.append(dict(target=target, threshold=t, horizon=horizon, method=method,
                                         pairs=len(y), positive=int(y.sum()), comparison1=first, comparison2=second,
                                         reference_AP=ap[first], new_AP=ap[second], delta_AP=ap[second]-ap[first],
                                         lo95=lo, hi95=hi, finite_draws=int(np.isfinite(delta).sum())))
    save_table(predictions, out / "first-seen-adult-predictions.csv.gz")
    result = pd.DataFrame(rows)
    save_table(result, out / "first-seen-adult-scores.csv")
    print(result.query("target=='D7_and_D8' and threshold==1 and horizon=='early'").to_string(index=False))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
