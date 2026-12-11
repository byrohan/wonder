"""When does contact frequency add to contemporaneous larval synapse evidence?"""
import warnings
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from cohort import make_cohort
from fetch import ROOT, fetch
from models import EARLY, SEED, nested_scores, split_rows
from uncertainty import bootstrap_predictions


def main():
    fetch()
    frame, _ = make_cohort()
    outer = split_rows(frame, 5, SEED)
    summary = []
    comparisons = []
    for h in range(2, 7):
        f = frame.copy()
        features = EARLY.copy()
        if h > 2:
            for prefix in ("syn","reverse"):
                sub = f[[prefix+str(i) for i in range(3,h+1)]]
                count, log_total = "n_"+prefix,"log_"+prefix
                f[count] = sub.gt(0).sum(axis=1)
                f[log_total] = np.log1p(sub.sum(axis=1))
                features.extend([count,log_total])
        observed = f[[f"area{i}" for i in range(2,h+1)]].gt(0)
        f["repeats"] = observed.sum(axis=1)
        f["latest"] = observed.iloc[:,-1].astype(int)
        f["earlier_repeats"] = f["repeats"]-f["latest"]
        # Scale by a fixed 0.01 square micrometre. Zero is an ordinary value.
        f["log_latest_area"] = np.log1p(f[f"area{h}"] / 10000)
        options = {"baseline": [], "count": ["repeats"],
                   "last_area": ["latest","log_latest_area"]}
        if h > 2:
            options["last_plus_history"] = ["latest","log_latest_area","earlier_repeats"]
        for t in (1,2):
            y = f[f"y{t}"].to_numpy()
            probabilities = {}
            for name,extra in options.items():
                score, _ = nested_scores(f,y,features+extra,outer,SEED)
                probabilities[name] = score
                summary.append(dict(horizon=h,threshold=t,model=name,pairs=len(f),positive=int(y.sum()),
                                    AP=average_precision_score(y,score)))
            for base,extended in [("baseline","count"),("last_area","last_plus_history")]:
                if extended not in probabilities:
                    continue
                p = [probabilities[v] for v in (base,extended)]
                ap = [average_precision_score(y,score) for score in p]
                sims = bootstrap_predictions(f,y,p,4000,SEED+13)
                low,high = np.quantile(sims[:,1]-sims[:,0],[.025,.975])
                comparisons.append(dict(horizon=h,threshold=t,base=base,extended=extended,base_AP=ap[0],extended_AP=ap[1],
                                        delta_AP=ap[1]-ap[0],lo95=low,hi95=high))
        print(f"Scored larval horizon {h}.",flush=True)
    out = ROOT / "results"
    save_table(pd.DataFrame(summary),out/"horizon-scores.csv")
    result=pd.DataFrame(comparisons)
    save_table(result,out/"horizon-comparisons.csv")
    print(result.to_string(index=False))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
