"""Separate adult scoring step for frozen, larva-trained predictions."""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from fetch import ROOT
from uncertainty import bootstrap_predictions


def main():
    out=ROOT/"results"
    p=pd.read_csv(out/"juvenile-only-predictions.csv.gz")
    d=pd.read_csv(out/"pairs.csv.gz",usecols=["pre","post","y1","y2","family_pre","family_post"])
    n=pd.read_csv(out/"n2u-labels.csv.gz")
    assert set(zip(p.pre,p.post))==set(zip(d.pre,d.post))==set(zip(n.pre,n.post))
    f=p.merge(d,on=["pre","post"],validate="one_to_one").merge(n,on=["pre","post"],validate="one_to_one")
    rows=[]
    for t in (1,2):
        targets={"D5_and_D6": f[f"surrogate{t}"], "D7_and_D8": f[f"y{t}"],
                 "Cook_N2U": (f.Cook_N2U>=t).astype(int), "White_Durbin_N2U": (f.White_Durbin_N2U>=t).astype(int)}
        for name,target in targets.items():
            y=target.to_numpy()
            for h in ("early","matched"):
                scores=[f[f"p_{h}_{key}_{t}"].to_numpy() for key in ("base","any_contact","large_contact")]
                ap=[average_precision_score(y,v) for v in scores]
                sims=bootstrap_predictions(f,y,scores,4000,20261223)
                for j,key in enumerate(("any_contact","large_contact"),1):
                    lo,hi=np.percentile(sims[:,j]-sims[:,0],[2.5,97.5])
                    rows.append(dict(evaluation=name,training_target="D5_and_D6",baseline=h,adult_or_larval_threshold=t,
                                     contact_feature=key,pairs=len(y),positive=int(y.sum()),base_AP=ap[0],
                                     extended_AP=ap[j],delta_AP=ap[j]-ap[0],lo95=lo,hi95=hi))
    scores=pd.DataFrame(rows)
    save_table(scores,out/"juvenile-only-evaluation.csv")
    print(scores.to_string(index=False))


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
