"""Score frozen predictions against two annotations of a third adult, N2U."""
from collections import Counter
import json
import csv

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from fetch import CACHE, ROOT, fetch
from uncertainty import bootstrap_predictions


def read_cook():
    """Use the N2U-only count file redistributed with the Witvliet analysis."""
    counts, names = Counter(), set()
    with (CACHE / "data/legacy_data/wormwiring_N2U.txt").open() as f:
        for pre,post,value in csv.reader(f,delimiter="\t"):
            pre,post = [name.rstrip(".").removesuffix("_old") for name in (pre,post)]
            names.update((pre,post))
            counts[pre,post] += int(value)
    return counts, names


def read_white():
    """Reconcile paired Send/Receive listings within each synapse type.

    Mirror entries report the same observation. The authors' reading of the
    Durbin transcription takes their maximum before summing joint and simple sites.
    """
    per_type, names = Counter(), set()
    with (CACHE / "data/legacy_data/durbin.txt").open() as f:
        for row in csv.reader(f,delimiter="\t"):
            pre,post,kind,specimen,value = row[:5]
            if specimen != "N2U":
                continue
            pre,post = [("PVT" if n == "DVB" else n) for n in (pre,post)]
            names.update((pre,post))
            if kind == "Gap_junction":
                continue
            assert kind in {"Receive","Receive_joint","Send","Send_joint"}
            if kind.startswith("Receive"):
                pre,post = post,pre
            key = pre,post,kind.endswith("_joint")
            per_type[key] = max(per_type[key],int(value))
    counts = Counter()
    for (pre,post,_),value in per_type.items():
        counts[pre,post] += value
    return counts, names


def main():
    fetch(manifest_name="external-sha256.json")
    out = ROOT / "results"
    frame = pd.read_csv(out / "pairs.csv.gz")
    names = set(frame.pre) | set(frame.post)
    labels = frame[["pre","post"]].copy()
    audits, summaries = {}, []
    for source,(counts,roster) in [("Cook_N2U",read_cook()),("White_Durbin_N2U",read_white())]:
        assert names <= roster, sorted(names-roster)
        sites = np.array([counts[pre,post] for pre,post in zip(frame.pre,frame.post)])
        labels[source] = sites
        audits[source] = {"eligible_neurons_on_roster":len(names), "eligible_rows":len(sites),
                          "positive_one":int((sites>=1).sum()),"positive_two":int((sites>=2).sum())}
        for t in (1,2):
            y = (sites >= t).astype(int)
            for h in ("early","matched"):
                p = [frame[f"p_{h}_{m}_{t}"].to_numpy() for m in ("base","contact")]
                ap = [average_precision_score(y, pi) for pi in p]
                sim = bootstrap_predictions(frame,y,p,4000,20261223)
                lower,upper = np.quantile(sim[:,1]-sim[:,0],[.025,.975])
                summaries.append(dict(annotation=source, threshold=t, baseline=h, pairs=len(y), positives=int(y.sum()),
                                      prevalence=y.mean(), base_AP=ap[0], contact_AP=ap[1], delta_AP=ap[1]-ap[0],
                                      lo95=lower, hi95=upper))
    save_table(labels,out/"n2u-labels.csv.gz")
    scores = pd.DataFrame(summaries)
    save_table(scores,out/"n2u-scores.csv")
    for t in (1,2):
        yes = labels.Cook_N2U >= t
        old = labels.White_Durbin_N2U >= t
        audits[f"agreement_at_{t}"] = {"both":int((yes&old).sum()),"Cook_only":int((yes&~old).sum()),
                                      "White_only":int((old&~yes).sum()),"neither":int((~old&~yes).sum())}
    (out/"n2u-audit.json").write_text(json.dumps(audits,indent=2)+"\n")
    print(scores.to_string(index=False))

if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
