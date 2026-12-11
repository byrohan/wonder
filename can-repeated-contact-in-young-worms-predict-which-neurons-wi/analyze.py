"""Rebuild the primary cohort, predictions, curves and paired uncertainty."""
import argparse
import json
import os
from pathlib import Path

from fetch import ROOT, fetch
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "cache/matplotlib"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, precision_recall_curve, brier_score_loss
from threadpoolctl import threadpool_limits

from cohort import make_cohort
from models import EARLY, LATER, SEED, nested_scores, split_rows
from uncertainty import bootstrap_predictions

OUT = ROOT / "results"


def save_table(frame, file):
    compression = {"method": "gzip", "mtime": 0} if file.suffix == ".gz" else None
    frame.to_csv(file, index=False, float_format="%.12g", compression=compression)


def main(out=OUT, draws=4000, seed=SEED):
    fetch()
    out.mkdir(parents=True, exist_ok=True)
    frame, audit = make_cohort()
    (out / "cohort-audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    outer = split_rows(frame, 5, seed)
    fold = np.full(len(frame), -1)
    for k, (_, test) in enumerate(outer):
        fold[test] = k
    frame["fold"] = fold
    assert (fold >= 0).all()
    summaries, tuning, curves, fold_scores = [], [], [], []
    fig, axes = plt.subplots(2, 2, figsize=(9, 7), sharex=True, sharey="row")
    for col, (baseline, features) in enumerate([("early", EARLY), ("matched", EARLY + LATER)]):
        for row, threshold in enumerate((1, 2)):
            y = frame[f"y{threshold}"].to_numpy()
            ap = []
            scores = []
            ax = axes[row, col]
            for extended, label, color in [(False, "Baseline", "#52657b"), (True, "+ contact frequency", "#a13c15")]:
                model = "contact" if extended else "base"
                column = f"p_{baseline}_{model}_{threshold}"
                x = features + (["contact_count"] if extended else [])
                prob, details = nested_scores(frame, y, x, outer, seed)
                frame[column] = prob
                scores.append(prob)
                ap.append(average_precision_score(y, prob))
                for item in details:
                    tuning.append(dict(baseline=baseline, threshold=threshold, model=model, **item))
                precision, recall, cut = precision_recall_curve(y, prob)
                curves.append(pd.DataFrame(dict(baseline=baseline, threshold=threshold, model=model,
                                                precision=precision, recall=recall, cutoff=np.r_[cut, np.nan])))
                ax.step(recall, precision, where="post", lw=1.1, color=color, label=f"{label}  {ap[-1]:.3f}")
                for k, (_, idx) in enumerate(outer):
                    fold_scores.append(dict(baseline=baseline, threshold=threshold, model=model, fold=k,
                                            pairs=len(idx), positives=int(y[idx].sum()),
                                            AP=average_precision_score(y[idx], prob[idx])))
            sims = bootstrap_predictions(frame, y, scores, draws, seed + 13)
            delta = sims[:, 1] - sims[:, 0]
            low, high = np.nanpercentile(delta, [2.5, 97.5])
            summaries.append(dict(baseline=baseline, adult_threshold=threshold, pairs=len(y), positive=int(y.sum()),
                                  base_AP=ap[0], contact_AP=ap[1], delta_AP=ap[1]-ap[0], lo95=low, hi95=high,
                                  draws=draws, valid_draws=int(np.isfinite(delta).sum()),
                                  base_Brier=brier_score_loss(y,scores[0]), contact_Brier=brier_score_loss(y,scores[1])))
            ax.axhline(y.mean(), color="0.5", lw=0.8, ls="--", label=f"Prevalence  {y.mean():.3f}")
            ax.set(xlim=(0,1), ylim=(0,1), title=f"{baseline.capitalize()} baseline · ≥{threshold} site(s) in each adult")
            ax.legend(loc="upper right", fontsize=8)
    axes[0,0].set_ylabel("Precision")
    axes[1,0].set_ylabel("Precision")
    for ax in axes[-1]:
        ax.set_xlabel("Recall")
    fig.suptitle("Predicting adult chemical connections from larval reconstructions")
    fig.tight_layout()
    fig.savefig(out / "precision-recall.png", dpi=150)
    plt.close(fig)
    for data, name in [(frame, "pairs.csv.gz"), (pd.DataFrame(summaries), "summary.csv"),
                       (pd.DataFrame(tuning), "inner-tuning.csv"), (pd.DataFrame(fold_scores), "fold-scores.csv"),
                       (pd.concat(curves, ignore_index=True), "pr-curves.csv.gz")]:
        save_table(data, out / name)
    print(pd.DataFrame(summaries).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--draws", type=int, default=4000)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        main(args.out, args.draws, args.seed)
