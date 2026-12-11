"""Rank blind components by similarity to surveyed wreck examples.

Inventory proximity is used only to assign labels, split training examples
and evaluate the outcome. No chart positions enter the model features.
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.ensemble import ExtraTreesClassifier

from benchmark import PILOT
from extension import SURVEYS
from fetch import CACHE
from inventories import gsi,nms,ukho,xy
from regional import tag,cohort,catalog

TRAIN=list(PILOT)+list(SURVEYS)
COLS=('length beam aspect area fill hi mean spread peak rough hf contrast edge bg_max '
      'bg_min cover pointiness regularity support density score small large intensity '
      'slope hollow').split()


def features(f):
    tree=cKDTree(xy(f))
    f['small']=tree.query_ball_point(xy(f),100,return_length=True)
    f['large']=tree.query_ball_point(xy(f),400,return_length=True)
    f['intensity']=f.hi/(f.beam+1)
    f['slope']=f.peak/(f.hi+.01)
    f['hollow']=-f.bg_min/(f.rough+.05)
    return f


def frames(keys,dbs):
    for s in keys:
        path=CACHE/(s+'.csv')
        if not path.is_file():
            raise ValueError('Missing search cache for '+s)
        df=pd.read_csv(path)
        if not df.empty:
            yield s,features(tag(df,dbs))


def examples(dbs):
    """One positive per detected GSI site. Background includes hard negatives."""
    rows=[]
    for s,f in frames(TRAIN,dbs):
        g=dbs[0]
        t=g[g.survey_id.eq(s)]
        hits=cKDTree(xy(f)).query_ball_point(xy(t),50)
        pos=sorted(set(min(ix) for ix in hits if ix))
        bg=f.index[f.dm>200].to_numpy()
        r=np.random.default_rng(20261211+TRAIN.index(s))
        # Always keep the first 1,000 hard controls and sample the remainder.
        neg=np.r_[bg[:1000],r.permutation(bg[1000:].copy())[:3000]]
        for sel,flag in [(pos,1),(neg,0)]:
            if len(sel):
                subset=f.loc[sel,['survey']+COLS].copy()
                subset['y']=flag
                rows.append(subset)
    return pd.concat(rows,ignore_index=True)


def fit(ex,seed):
    # The returned vote is a ranking signal, not a posterior probability.
    model=ExtraTreesClassifier(n_estimators=256,min_samples_leaf=2,
                    max_features='sqrt',class_weight='balanced',n_jobs=1,random_state=seed)
    return model.fit(ex[COLS],ex.y)


def test(t,f,score):
    """At a fixed review budget, count records near at least one proposal."""
    ix=np.argsort(-score,kind='stable')
    x=xy(f)[ix]
    keep=[]
    for i,pt in enumerate(x):
        if not keep or np.min(np.linalg.norm(x[keep]-pt,axis=1))>=100:
            keep.append(i)
        if len(keep)==10:
            break
    k=cKDTree(x[:10]).query(xy(t))[0]<=50
    m=cKDTree(x[keep]).query(xy(t))[0]<=50
    return k,m


def validate(dbs,ex,sets,train=False,rep=1):
    g=dbs[0]
    rows=[]
    start=time.monotonic()
    models=[]
    if not train:
        for seed in range(rep):
            models.append(fit(ex,19170207+seed))
    for s,f in frames(sets,dbs):
        if train:
            models=[fit(ex[ex.survey!=s],19170207+j) for j in range(rep)]
        votes=np.stack([model.predict_proba(f[COLS])[:,1] for model in models])
        vote=votes.mean(axis=0)
        f['vote']=vote
        f['scatter']=votes.std(axis=0)
        # Local file maps only to 1-based rank within a survey. Keep private.
        name=s+('-oof' if train else '-held')
        f[['rank','vote','scatter']].to_csv(CACHE/(name+'.csv'),index=False)
        tgt=g[g.survey_id.eq(s)]
        # Restrict to records for which a proposal exists within 50 m.
        # This conditional ranking test does not count detector misses.
        ok=cKDTree(xy(f)).query(xy(tgt))[0]<=50
        t=tgt[ok]
        base,base_sep=test(t,f,f.score.to_numpy())
        learned,learned_sep=test(t,f,vote)
        rows.append(dict(survey=s,recoverable=len(t),original=base.sum(),model=learned.sum(),
            original_separated=base_sep.sum(),model_separated=learned_sep.sum(),
            gained=(~base&learned).sum(),lost=(base&~learned).sum(),
            near100_original=(f.dm.iloc[:10]<=100).sum(),
            near100_model=(f.iloc[np.argsort(-vote,kind='stable')[:10]].dm<=100).sum()))
        print(s,'elapsed',round(time.monotonic()-start),flush=True)
    return pd.DataFrame(rows)


def comparison(out,n=50000):
    groups=out[out.recoverable>0]
    print(out.drop(columns='survey').sum().to_string())
    gen=np.random.default_rng(19170207)
    draw=gen.integers(len(groups),size=(n,len(groups)))
    dif=(groups.model-groups.original).to_numpy()[draw].sum(axis=1)
    den=groups.recoverable.to_numpy()[draw].sum(axis=1)
    print('paired survey resampling, pp change 2.5%,50%,97.5%',
          np.round(np.percentile(100*dif/den,[2.5,50,97.5]),2))


def main(stage,rep=1):
    dbs=gsi(),nms(),ukho()
    ex=examples(dbs)
    print('training labels',ex.y.value_counts().to_dict(),flush=True)
    if stage=='cross':
        out=validate(dbs,ex,TRAIN,train=True,rep=rep)
    else:
        if stage=='regional':
            keys=cohort(catalog())
        else:
            if stage=="coastal":
                from coastwise import selection
            else:
                from shelf import selection
            keys=selection(catalog())
        if not all((CACHE/(s+'-'+stage+'.json')).exists() for s in keys):
            print('Missing legs will be excluded')
        keys=[s for s in keys if (CACHE/(s+'-'+stage+'.json')).exists()]
        out=validate(dbs,ex,keys,rep=rep)
    out.to_csv(CACHE/(stage+'-comparison.csv'),index=False)
    comparison(out)
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['cross','regional','coastal','shelf'])
    parser.add_argument('--rep',type=int,default=3)
    args=parser.parse_args()
    main(args.stage,args.rep)
