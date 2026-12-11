"""Refit the entire nested comparison under paired neuron-family resampling.

The original outer and inner group assignments are fixed. Every sampled training
population gets its own means, scales, penalty selection and fitted coefficients.
Both outer test AP and inner validation AP use the bootstrap multiplicities.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from fetch import ROOT, fetch
from models import CAT, EARLY, LATER, PENALTIES, SEED, encoder, learner, split_rows
from cohort import make_cohort
from uncertainty import family_indices


class BootstrapDesign:
    def __init__(self, frame):
        self.frame = frame
        self.names, self.a, self.b = family_indices(frame)
        self.outcomes = {i: frame[f"y{i}"].to_numpy() for i in (1, 2)}
        self.outer = split_rows(frame, 5, SEED)
        self.nested = []
        for k,(train, _) in enumerate(self.outer):
            inner = split_rows(frame.iloc[train], 4, SEED + 101 + k)
            self.nested.append([(train[i],train[j]) for i,j in inner])

    def encode_weighted(self, cols, train, test, weights):
        train = train[weights[train] > 0]
        test = test[weights[test] > 0]
        enc = encoder(cols, CAT)
        enc.fit(self.frame.iloc[np.repeat(train, weights[train])])
        xt = enc.transform(self.frame.iloc[train])
        xv = enc.transform(self.frame.iloc[test])
        return train, test, xt, xv

    def fit_pair(self, cols, weights):
        # Both endpoints can be assessed with the same fold-specific design.
        probabilities = {k: np.zeros(len(weights)) for k in self.outcomes}
        for k,(train,test) in enumerate(self.outer):
            inner = [self.encode_weighted(cols, a, b, weights) for a,b in self.nested[k]]
            ot, ov, xt, xv = self.encode_weighted(cols, train, test, weights)
            for threshold,y in self.outcomes.items():
                score_by_c = []
                for c in PENALTIES:
                    scores = []
                    for ti,vi,train_x,val_x in inner:
                        m = learner(c).fit(train_x, y[ti], sample_weight=weights[ti])
                        scores.append(average_precision_score(y[vi], m.predict_proba(val_x)[:,1], sample_weight=weights[vi]))
                    score_by_c.append(np.mean(scores))
                chosen = PENALTIES[int(np.argmax(score_by_c))]
                m = learner(chosen).fit(xt,y[ot],sample_weight=weights[ot])
                probabilities[threshold][ov] = m.predict_proba(xv)[:,1]
        return probabilities

    def run(self, replicate):
        if replicate == -1:
            weights = np.ones(len(self.a), dtype=int)
        else:
            rng = np.random.default_rng(np.random.SeedSequence([SEED, 377, replicate]))
            n = len(self.names)
            copies = rng.multinomial(n, np.full(n,1/n))
            weights = copies[self.a] * np.where(self.a == self.b, 1, copies[self.b])
        rows = []
        for baseline, numeric in [("early", EARLY),("matched", EARLY + LATER)]:
            aps = {}
            for extended in (False, True):
                cols = numeric + (["contact_count"] if extended else [])
                probabilities = self.fit_pair(cols, weights)
                for threshold, p in probabilities.items():
                    aps[extended,threshold] = average_precision_score(self.outcomes[threshold],p,sample_weight=weights)
                    if replicate == -1:
                        suffix = "contact" if extended else "base"
                        expected = self.frame[f"p_{baseline}_{suffix}_{threshold}"]
                        np.testing.assert_allclose(p, expected, atol=2e-5, rtol=0)
            for threshold in self.outcomes:
                rows.append(dict(replicate=replicate, baseline=baseline, threshold=threshold,
                                 base_AP=aps[False,threshold], contact_AP=aps[True,threshold],
                                 delta_AP=aps[True,threshold]-aps[False,threshold],
                                 positive_weight=int(np.dot(weights,self.outcomes[threshold])),
                                 unique_pairs=int(np.count_nonzero(weights))))
        return rows


def initialize(path):
    global DESIGN, THREADS
    THREADS = threadpool_limits(limits=1)
    warnings.filterwarnings("ignore", category=FutureWarning, module=r"sklearn\.linear_model\._logistic")
    frame, _ = make_cohort()
    saved = pd.read_csv(path)
    assert frame[["pre", "post"]].equals(saved[["pre", "post"]])
    for col in saved.columns:
        if col.startswith("p_"):
            frame[col] = saved[col]
    DESIGN = BootstrapDesign(frame)


def run_one(replicate):
    return DESIGN.run(replicate)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draws", type=int, default=500)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--out", type=Path, default=ROOT / "results/refit-draws.csv")
    args = parser.parse_args()
    fetch()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    path = ROOT / "results/pairs.csv.gz"
    if args.out.is_file():
        completed = pd.read_csv(args.out)
        assert not completed.duplicated(["replicate","baseline","threshold"]).any()
        assert (completed.groupby("replicate").size() == 4).all()
        done = set(completed.replicate)
    else:
        done = set()
    todo = [r for r in [-1, *range(args.start, args.start+args.draws)] if r not in done]
    if not todo:
        print("All requested draws already present. Select a new --out path for a fresh run.")
        print(completed[completed.replicate >= 0].groupby(["baseline","threshold"]).delta_AP.quantile([.025,.5,.975]))
        return
    with ProcessPoolExecutor(max_workers=args.jobs, initializer=initialize, initargs=(path,)) as pool:
        for rows in pool.map(run_one, todo, chunksize=1):
            new = pd.DataFrame(rows)
            new.to_csv(args.out, mode="a",header=not args.out.exists(),index=False,float_format="%.12g")
            if rows[0]["replicate"] % 10 == 0 or rows[0]["replicate"] == -1:
                print(f"Finished replicate {rows[0]['replicate']}",flush=True)
    completed = pd.read_csv(args.out)
    print(completed[completed.replicate >= 0].groupby(["baseline","threshold"]).delta_AP.quantile([.025,.5,.975]))


if __name__ == "__main__":
    main()
