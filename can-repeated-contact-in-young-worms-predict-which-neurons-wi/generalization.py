"""Compare family-pair holdouts with entirely unseen endpoint families."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement
import os
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from cohort import make_cohort
from fetch import ROOT, fetch
from models import EARLY, LATER, SEED, split_rows, nested_scores
from uncertainty import family_indices


def no_endpoints(frame, seed):
    names,pre,post = family_indices(frame)
    rng = np.random.default_rng(seed)
    buckets = np.empty(len(names),dtype=int)
    buckets[rng.permutation(len(names))] = np.arange(len(names)) % 5
    left,right = buckets[pre], buckets[post]
    splits = []
    coverage = np.zeros(len(frame),dtype=int)
    for i,j in combinations_with_replacement(range(5),2):
        test = np.flatnonzero(((left==i)&(right==j))|((left==j)&(right==i)))
        train = np.flatnonzero((left!=i)&(left!=j)&(right!=i)&(right!=j))
        train_nodes = set(pre[train]) | set(post[train])
        test_nodes = set(pre[test]) | set(post[test])
        assert train_nodes.isdisjoint(test_nodes)
        coverage[test] += 1
        splits.append((train,test))
    assert (coverage == 1).all()
    return splits


def initialize():
    global FRAME, THREADS
    warnings.filterwarnings("ignore",category=FutureWarning,module=r"sklearn\.linear_model\._logistic")
    THREADS = threadpool_limits(limits=1)
    FRAME,_ = make_cohort()


def evaluate(task):
    scheme, rep = task
    seed = SEED + rep
    outer = split_rows(FRAME,5,seed) if scheme == "pair" else no_endpoints(FRAME,seed)
    rows = []
    for t in (1,2):
        y = FRAME[f"y{t}"].to_numpy()
        for name,cols in [("early",EARLY),("matched",EARLY+LATER)]:
            scores = [nested_scores(FRAME,y,cols+new,outer,seed)[0] for new in ([],["contact_count"])]
            ap = [average_precision_score(y,score) for score in scores]
            rows.append(dict(scheme=scheme,seed=seed,baseline=name,threshold=t,base_AP=ap[0],contact_AP=ap[1],
                             delta_AP=ap[1]-ap[0],folds=len(outer),min_train=min(len(a) for a,_ in outer),
                             max_train=max(len(a) for a,_ in outer)))
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=2)
    parser.add_argument("--pair-seeds",type=int,default=20)
    parser.add_argument("--cold-seeds",type=int,default=10)
    args=parser.parse_args()
    fetch()
    tasks=[(scheme,rep) for scheme,count in [("pair",args.pair_seeds),("cold",args.cold_seeds)] for rep in range(count)]
    results=[]
    with ProcessPoolExecutor(max_workers=args.jobs,initializer=initialize) as pool:
        for rows in pool.map(evaluate,tasks):
            results.extend(rows)
            print("Scored",rows[0]["scheme"],rows[0]["seed"],flush=True)
    result=pd.DataFrame(results)
    save_table(result,ROOT/"results/generalization.csv")
    print(result.groupby(["scheme","baseline","threshold"]).delta_AP.agg(["min","median","max"]))


if __name__=="__main__":
    main()
