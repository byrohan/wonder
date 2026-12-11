"""Cohort definitions, nonlinear birth area and contact-size thresholds."""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from cohort import make_cohort
from fetch import ROOT, fetch
from models import EARLY,LATER,SEED,nested_scores,split_rows
from uncertainty import bootstrap_predictions


def main():
    fetch()
    full,_ = make_cohort()
    # Hinge locations in square micrometres are fixed before fitting.
    hinges=[]
    for area in (.01,.05,.2,1.0):
        name="hinge_"+str(area)
        full[name]=np.maximum(0, full.birth_log_area-np.log(1e6*area))
        hinges.append(name)
    frames=[
        ("no_D1_either_direction",full.loc[full.reverse1==0],[]),
        ("absent_D1_and_D2",full.loc[full.syn2==0],[]),
        ("absent_all_six_larvae",full.loc[full[[f"syn{i}" for i in range(1,7)]].sum(axis=1)==0],[]),
        ("nonlinear_birth_area",full,hinges),
    ]
    results=[]
    for name,frame,extra in frames:
        f=frame.reset_index(drop=True)
        outer=split_rows(f,5,SEED)
        for t in (1,2):
            y=f[f"y{t}"].to_numpy()
            for baseline,cols in [("early",EARLY),("matched",EARLY+LATER)]:
                scores=[nested_scores(f,y,cols+extra+added,outer,SEED)[0] for added in ([],["contact_count"])]
                add_comparison(results,name,baseline,t,f,y,scores)
        print("Completed",name,flush=True)
    # Original cohort and folds. One fixed physical area threshold per comparison.
    f=full.copy()
    outer=split_rows(f,5,SEED)
    original=pd.read_csv(ROOT/"results/pairs.csv.gz")
    assert f[["pre","post"]].equals(original[["pre","post"]])
    for sq_um in (.01,.05,.10):
        f["size_threshold_count"]=f[[f"area{i}" for i in range(2,7)]].gt(sq_um*1e6).sum(axis=1)
        for t in (1,2):
            y=f[f"y{t}"].to_numpy()
            for baseline,cols in [("early",EARLY),("matched",EARLY+LATER)]:
                p=nested_scores(f,y,cols+["size_threshold_count"],outer,SEED)[0]
                base=original[f"p_{baseline}_base_{t}"].to_numpy()
                add_comparison(results,f"contact_above_{sq_um}_um2",baseline,t,f,y,[base,p])
        print("Completed area threshold",sq_um,flush=True)
    result=pd.DataFrame(results)
    save_table(result,ROOT/"results/sensitivity.csv")
    print(result.to_string(index=False))


def add_comparison(rows,name,baseline,t,f,y,scores):
    ap=[average_precision_score(y,p) for p in scores]
    draws=bootstrap_predictions(f,y,scores,4000,SEED+13)
    lo,hi=np.nanpercentile(draws[:,1]-draws[:,0],[2.5,97.5])
    rows.append(dict(test=name,baseline=baseline,threshold=t,pairs=len(f),positive=int(y.sum()),
                     base_AP=ap[0], contact_AP=ap[1],delta_AP=ap[1]-ap[0],lo95=lo,hi95=hi))


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
