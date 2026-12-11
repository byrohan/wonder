"""Evaluate every subset of the five post-hatch area measurements without selection."""
from itertools import combinations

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
    f, _ = make_cohort()
    outer = split_rows(f, 5, SEED)
    ext = pd.read_csv(out / "n2u-labels.csv.gz")
    assert f[["pre", "post"]].equals(ext[["pre", "post"]])
    subsets = [s for k in range(1, 6) for s in combinations(range(2, 7), k)]
    full = len(subsets)-1
    tables = {"individual": [], "sizes": [], "contrasts": []}
    for t in (1, 2):
        train = f[f"y{t}"].to_numpy()
        targets = {"D7_and_D8": train, "Cook_N2U": (ext.Cook_N2U >= t).astype(int).to_numpy(),
                   "White_Durbin_N2U": (ext.White_Durbin_N2U >= t).astype(int).to_numpy()}
        for horizon, baseline in [("early", EARLY), ("matched", EARLY + LATER)]:
            scores = []
            for subset in subsets:
                cols = [f"area{i}" for i in subset]
                f["window_area"] = np.log1p(f[cols].mean(axis=1) / 10000)
                p, _ = nested_scores(f, train, baseline + ["window_area"], outer)
                scores.append(p)
            for label, y in targets.items():
                ap = np.array([average_precision_score(y, p) for p in scores])
                draws = bootstrap_predictions(f, y, scores, 4000, SEED+13)
                central = dict(threshold=t, horizon=horizon, target=label)
                for i, subset in enumerate(subsets):
                    tables["individual"].append(dict(**central, larval_stages=",".join(map(str, subset)),
                                                     measurements=len(subset), AP=ap[i]))
                # Equal weight for every subset of size k. This is expected AP
                # under uniform subset choice, not AP of a probability ensemble.
                singles = [i for i, subset in enumerate(subsets) if len(subset)==1]
                base = ap[singles].mean()
                for k in range(1, 6):
                    idx = [i for i, subset in enumerate(subsets) if len(subset)==k]
                    delta = draws[:, idx].mean(axis=1) - draws[:, singles].mean(axis=1)
                    lo, hi = np.quantile(delta, [.025, .975])
                    tables["sizes"].append(dict(**central, measurements=k, subsets=len(idx), mean_AP=ap[idx].mean(),
                                                min_AP=min(ap[idx]), max_AP=max(ap[idx]),
                                                gain_vs_uniform_one=ap[idx].mean()-base, lo95=lo, hi95=hi))
                for h in range(3, 7):
                    last = subsets.index((h,))
                    history = subsets.index(tuple(range(2, h+1)))
                    delta = draws[:, history]-draws[:, last]
                    lo, hi = np.quantile(delta, [.025, .975])
                    tables["contrasts"].append(dict(**central, comparison="mean_through_h_minus_latest",
                                                    final_stage=h, reference_AP=ap[last], full_AP=ap[history],
                                                    delta_AP=ap[history]-ap[last], lo95=lo, hi95=hi))
                for h in range(2, 7):
                    dropped = subsets.index(tuple(i for i in range(2, 7) if i != h))
                    delta = draws[:, full] - draws[:, dropped]
                    lo, hi = np.quantile(delta, [.025, .975])
                    tables["contrasts"].append(dict(**central, comparison="all_five_minus_omit_h", final_stage=h,
                                                    reference_AP=ap[dropped], full_AP=ap[full],
                                                    delta_AP=ap[full]-ap[dropped], lo95=lo, hi95=hi))
            print("Scored", horizon, t, flush=True)
    for name, data in tables.items():
        save_table(pd.DataFrame(data), out / f"area-windows-{name}.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
