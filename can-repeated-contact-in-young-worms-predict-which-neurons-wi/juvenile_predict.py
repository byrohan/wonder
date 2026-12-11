"""Learn exclusively from larval records, then freeze a score for every pair.

The source manifest for this program contains no adult data. D1–D4 are the
predictor window. The target is a directed connection present in both D5 and D6.
"""
import hashlib
import json

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyze import save_table
from cohort import build_features, metadata, membrane_contacts, site_counts
from fetch import ROOT, fetch
from models import EARLY, SEED, nested_scores, split_rows


def juvenile_training_frame():
    fetch(manifest_name="juvenile-sha256.json")
    info=metadata()
    contacts={i:membrane_contacts(i) for i in range(1,7)}
    syn={i:site_counts(i)[0] for i in range(1,7)}
    names=sorted(set(info).intersection(*(set(c.columns) for c in contacts.values())))
    rows=build_features(names,info,contacts,syn)
    # Preserve only predictors observed by the end of D4, plus the two
    # columns used to construct the surrogate training target.
    keep=["pre","post","group","family_pre","family_post","pre_class","post_class","type_pair",*EARLY,
          "area2","area3","area4","syn3","syn4","reverse3","reverse4","syn5","syn6"]
    f=rows.loc[:,keep].copy()
    for t in (1,2):
        f[f"y{t}"]=((f.syn5>=t)&(f.syn6>=t)).astype(int)
    f=f.drop(columns=["syn5","syn6"])
    extra=[]
    for prefix in ("syn","reverse"):
        window=f[[prefix+"3",prefix+"4"]]
        count,log_total="n_"+prefix,"log_"+prefix
        f[count]=window.gt(0).sum(axis=1)
        f[log_total]=np.log1p(window.sum(axis=1))
        extra.extend([count,log_total])
    areas=f[["area2","area3","area4"]]
    f["any_contact"]=areas.gt(0).sum(axis=1)
    f["large_contact"]=areas.gt(100000).sum(axis=1)
    return f, extra


def main():
    f, extra = juvenile_training_frame()
    outer=split_rows(f,5,SEED)
    output=f[["pre","post"]].copy()
    for fold,(_,indices) in enumerate(outer):
        output.loc[indices,"juvenile_fold"]=fold
    output["juvenile_fold"]=output.juvenile_fold.astype(int)
    fits=[]
    for t in (1,2):
        y=f[f"y{t}"].to_numpy()
        output[f"surrogate{t}"]=y
        for h,cols in [("early",EARLY),("matched",EARLY+extra)]:
            for feature in ("base","any_contact","large_contact"):
                prob,params=nested_scores(f,y,cols+([] if feature=="base" else [feature]),outer,SEED)
                output[f"p_{h}_{feature}_{t}"]=prob
                fits.extend([dict(synapse_horizon=h,threshold=t,contact_feature=feature,**p) for p in params])
    out=ROOT/"results"
    out.mkdir(exist_ok=True)
    target=out/"juvenile-only-predictions.csv.gz"
    save_table(output,target)
    save_table(pd.DataFrame(fits),out/"juvenile-only-tuning.csv")
    print(f"Frozen {len(output)} larva-trained predictions per model. SHA-256 {hashlib.sha256(target.read_bytes()).hexdigest()}")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
