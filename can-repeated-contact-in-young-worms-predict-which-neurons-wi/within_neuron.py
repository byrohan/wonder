"""Measure how well each neuron ranks its own partners, weighting neurons equally."""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from analyze import save_table
from fetch import ROOT
from uncertainty import family_indices


class WithinNeuronAP:
    def __init__(self, anchor, y, score):
        self.order = np.lexsort((-score, anchor))
        groups = anchor[self.order]
        scores = score[self.order]
        self.y = y[self.order]
        self.ends = np.flatnonzero(np.r_[(groups[1:] != groups[:-1]) | (scores[1:] != scores[:-1]), True])
        self.group = groups[self.ends]
        self.first = np.flatnonzero(np.r_[True, self.group[1:] != self.group[:-1]])
        self.last = np.r_[self.first[1:]-1, len(self.ends)-1]
        self.groups = int(groups.max()) + 1

    def evaluate(self, weights):
        w = weights[self.order]
        total = np.cumsum(w)[self.ends]
        positive = np.cumsum(w*self.y)[self.ends]
        increments = np.diff(positive, prepend=0)
        starts = np.repeat(np.r_[0, total[self.last[:-1]]], np.diff(np.r_[self.first,len(total)]))
        prior_yes = np.repeat(np.r_[0, positive[self.last[:-1]]], np.diff(np.r_[self.first,len(total)]))
        n, hits = total-starts, positive-prior_yes
        precision = np.divide(hits,n,out=np.zeros_like(n,dtype=float),where=n>0)
        credited = np.bincount(self.group, weights=increments*precision, minlength=self.groups)
        den = hits[self.last]
        return np.divide(credited, den, out=np.full(self.groups, np.nan), where=den>0)


def main():
    out = ROOT / "results"
    f = pd.read_csv(out / "pairs.csv.gz")
    p = pd.read_csv(out / "area-predictions.csv.gz")
    ext = pd.read_csv(out / "mature-transfer-labels.csv.gz")
    for table in (p,ext):
        assert f[["pre","post"]].equals(table[["pre","post"]])
    families, a, b = family_indices(f)
    n = len(families)
    rng = np.random.default_rng(20261223)
    copies = rng.multinomial(n, np.full(n,1/n),size=2000)
    summary, individual = [], []
    for endpoint in ("pre","post"):
        neurons = sorted(set(f[endpoint]))
        anchor = f[endpoint].map({name:i for i,name in enumerate(neurons)}).to_numpy()
        family = f.drop_duplicates(endpoint).set_index(endpoint)["family_"+endpoint].loc[neurons]
        fam = family.map({name:i for i,name in enumerate(families)}).to_numpy()
        for t in (1,2):
            for target, y in [("D7_and_D8",f[f"y{t}"].to_numpy()),
                              ("N2U_and_JSH_region",(ext.N2U_and_JSH_region>=t).astype(int).to_numpy())]:
                for h in ("early","matched"):
                    feats = ("base","any","mean_area")
                    scores = [p[f"p_{h}_{k}_{t}"].to_numpy() for k in feats]
                    methods = [WithinNeuronAP(anchor,y,s) for s in scores]
                    point = np.array([m.evaluate(np.ones(len(f))) for m in methods])
                    eligible = np.isfinite(point[0])
                    for k in np.flatnonzero(eligible):
                        mask = anchor == k
                        for j in range(3):
                            np.testing.assert_allclose(point[j,k],average_precision_score(y[mask],scores[j][mask]),atol=1e-12)
                        individual.append(dict(endpoint=endpoint, neuron=neurons[k], target=target, threshold=t, horizon=h,
                                               candidates=mask.sum(), positives=y[mask].sum(), base_AP=point[0,k],
                                               count_AP=point[1,k], area_AP=point[2,k]))
                    boot = np.empty((len(copies),3))
                    for i,v in enumerate(copies):
                        w = v[a]*np.where(a==b,1,v[b])
                        values = np.array([m.evaluate(w) for m in methods])
                        valid = np.isfinite(values[0]) & (v[fam]>0)
                        boot[i] = np.average(values[:,valid],axis=1,weights=v[fam][valid])
                    for i,j in ((0,1),(0,2),(1,2)):
                        delta = point[j,eligible]-point[i,eligible]
                        lo,hi = np.quantile(boot[:,j]-boot[:,i],[.025,.975])
                        summary.append(dict(target=target, horizon=h, threshold=t, anchor=endpoint,
                                            neurons_total=len(neurons), neurons_with_positives=sum(eligible),
                                            first=feats[i], second=feats[j], first_macro_AP=point[i,eligible].mean(),
                                            second_macro_AP=point[j,eligible].mean(), delta_macro_AP=delta.mean(),
                                            improved=sum(delta>1e-12), tied=sum(abs(delta)<=1e-12),
                                            worsened=sum(delta < -1e-12), lo95=lo, hi95=hi))
    save_table(pd.DataFrame(summary),out/"within-neuron-summary.csv")
    save_table(pd.DataFrame(individual),out/"within-neuron-scores.csv")


if __name__ == "__main__":
    main()
