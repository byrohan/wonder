"""More precise percentile bounds and leave-one-family influence for the fixed scores."""
import argparse

import numpy as np
import pandas as pd
from scipy.stats import binom
from threadpoolctl import threadpool_limits

from fetch import ROOT
from models import SEED
from uncertainty import WeightedAP, family_indices


def main(draws):
    out = ROOT / "results"
    d = pd.read_csv(out / "pairs.csv.gz")
    names, pre, post = family_indices(d)
    methods, settings = [], []
    for baseline in ("early", "matched"):
        for t in (1, 2):
            y = d[f"y{t}"].to_numpy()
            settings.append((baseline,t))
            methods.extend([WeightedAP(y, d[f"p_{baseline}_{m}_{t}"]) for m in ("base","contact")])
    def deltas(w):
        scores = np.array([m(w) for m in methods])
        return scores[1::2] - scores[::2]
    point = deltas(np.ones(len(d)))
    dropped = []
    for i, name in enumerate(names):
        w = ((pre != i) & (post != i)).astype(int)
        score = deltas(w)
        for j, (h,t) in enumerate(settings):
            dropped.append(dict(excluded_family=name, retained_pairs=w.sum(), baseline=h, threshold=t, delta_AP=score[j],
                                change_from_all=score[j]-point[j]))
    pd.DataFrame(dropped).to_csv(out / "family-deletions.csv",index=False,float_format="%.12g")
    rng = np.random.default_rng(SEED+13)
    n = len(names)
    sims = np.empty((draws,len(settings)))
    for r in range(draws):
        copies = rng.multinomial(n, np.full(n,1/n))
        sims[r] = deltas(copies[pre]*np.where(pre==post,1,copies[post]))
    rows = []
    for j,(h,t) in enumerate(settings):
        ordered = np.sort(sims[:,j])
        assert np.isfinite(ordered).all()
        summary = dict(baseline=h, threshold=t, draws=draws, delta_AP=point[j])
        for q, label in [(0.025,"lo95"),(0.975,"hi95")]:
            summary[label] = np.quantile(ordered, q)
            lower, upper = binom.interval(.95, draws, q)
            summary[label+"_MC_low"] = ordered[max(0,int(lower)-1)]
            summary[label+"_MC_high"] = ordered[min(draws-1,int(upper))]
        rows.append(summary)
    result = pd.DataFrame(rows)
    result.to_csv(out/"fixed-uncertainty.csv",index=False,float_format="%.12g")
    print(result.to_string(index=False))

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--draws", type=int, default=100000)
    with threadpool_limits(limits=1):
        main(parser.parse_args().draws)
