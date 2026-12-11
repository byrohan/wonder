"""How many adult connections rank in the first 100, 500 or 1,000 predictions?"""
import numpy as np
import pandas as pd

from analyze import save_table
from fetch import ROOT
from uncertainty import family_indices

BUDGETS = np.array([100, 500, 1000])


class Ranking:
    def __init__(self, scores, labels):
        self.order = np.argsort(-scores, kind="stable")
        s = scores[self.order]
        self.ends = np.flatnonzero(np.r_[s[1:] != s[:-1], True])
        self.labels = labels[self.order]

    def precisions(self, weights):
        w = weights[self.order]
        totals = np.r_[0, np.cumsum(w)[self.ends]]
        hits = np.vstack([np.zeros(self.labels.shape[1]), np.cumsum(self.labels*w[:, None], axis=0)[self.ends]])
        # Keep the same fraction of the resampled cohort; share a tied boundary
        # in proportion to its weight. Zero-weight score groups are skipped.
        limits = BUDGETS * (w.sum()/len(w))
        j = np.searchsorted(totals, limits, side="left")
        portion = (limits-totals[j-1])/(totals[j]-totals[j-1])
        selected = hits[j-1] + portion[:, None]*(hits[j]-hits[j-1])
        return selected/limits[:, None]


def main():
    out = ROOT / "results"
    f = pd.read_csv(out / "pairs.csv.gz")
    p = pd.read_csv(out / "area-predictions.csv.gz")
    n = pd.read_csv(out / "n2u-labels.csv.gz")
    ext = pd.read_csv(out / "mature-transfer-labels.csv.gz")
    for table in (p, n, ext):
        assert f[["pre", "post"]].equals(table[["pre", "post"]])
    names, a, b = family_indices(f)
    rng = np.random.default_rng(20261223)
    size = len(names)
    copies = rng.multinomial(size, np.full(size, 1/size), size=4000)
    rows = []
    for t in (1, 2):
        targets = {"D7_and_D8": f[f"y{t}"], "Cook_N2U": n.Cook_N2U >= t,
                   "White_Durbin_N2U": n.White_Durbin_N2U >= t, "N2U_and_JSH_region": ext.N2U_and_JSH_region >= t}
        y = np.column_stack(list(targets.values())).astype(float)
        for h in ("early", "matched"):
            keys = ["base", "any", "mean_area"]
            ranks = [Ranking(p[f"p_{h}_{k}_{t}"].to_numpy(), y) for k in keys]
            point = np.array([rank.precisions(np.ones(len(f))) for rank in ranks])
            sampled = np.empty((len(copies), *point.shape))
            for i, v in enumerate(copies):
                weights = v[a]*np.where(a==b, 1, v[b])
                sampled[i] = [rank.precisions(weights) for rank in ranks]
            for i, j in ((0,1), (0,2), (1,2)):
                lo, hi = np.quantile(sampled[:,j] - sampled[:,i], [.025,.975], axis=0)
                for k, budget in enumerate(BUDGETS):
                    for m, target in enumerate(targets):
                        first = point[i,k,m]
                        second = point[j,k,m]
                        rows.append(dict(target=target, horizon=h, threshold=t, top_k=budget, first=keys[i], second=keys[j],
                                         first_hits=first*budget, second_hits=second*budget, hit_difference=(second-first)*budget,
                                         first_precision=first, second_precision=second, delta_precision=second-first,
                                         lo95=lo[k,m], hi95=hi[k,m]))
    result = pd.DataFrame(rows)
    save_table(result, out/"shortlist-scores.csv")
    print(result.query("threshold==1 and target=='D7_and_D8' and horizon=='early'").to_string(index=False))


if __name__ == "__main__":
    main()
