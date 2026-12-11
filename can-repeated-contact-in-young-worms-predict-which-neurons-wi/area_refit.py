"""Refit the early mean-area, count and combined models in sampled neuron families."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from cohort import make_cohort
from contact_area import FEATURES, derive_area
from fetch import ROOT, fetch
from models import EARLY, SEED
from refit import BootstrapDesign


def initialize():
    global DESIGN, EXPECTED, EXTERNAL, THREADS
    THREADS = threadpool_limits(limits=1)
    warnings.filterwarnings("ignore", category=FutureWarning, module=r"sklearn\.linear_model\._logistic")
    f, _ = make_cohort()
    DESIGN = BootstrapDesign(derive_area(f))
    EXPECTED = pd.read_csv(ROOT / "results/area-predictions.csv.gz")
    EXTERNAL = pd.read_csv(ROOT / "results/n2u-labels.csv.gz")
    for table in (EXPECTED, EXTERNAL):
        assert f[["pre", "post"]].equals(table[["pre", "post"]])


def evaluate(replicate):
    weights = np.ones(len(DESIGN.a), dtype=int)
    if replicate >= 0:
        size = len(DESIGN.names)
        seed = np.random.SeedSequence([SEED, 377, replicate])
        copies = np.random.default_rng(seed).multinomial(size, np.full(size, 1 / size))
        weights = copies[DESIGN.a] * np.where(DESIGN.a == DESIGN.b, 1, copies[DESIGN.b])
    results = {}
    for name in ("base", "any", "mean_area", "mean_plus_any"):
        fits = DESIGN.fit_pair(EARLY + FEATURES[name], weights)
        for threshold, p in fits.items():
            if replicate == -1:
                np.testing.assert_allclose(p, EXPECTED[f"p_early_{name}_{threshold}"], rtol=0, atol=2e-5)
            targets = {"D7_and_D8": DESIGN.outcomes[threshold]}
            for annotation in ("Cook_N2U", "White_Durbin_N2U"):
                targets[annotation] = (EXTERNAL[annotation] >= threshold).astype(int).to_numpy()
            for target, y in targets.items():
                results.setdefault((threshold, target), {})[name] = average_precision_score(y, p, sample_weight=weights)
    rows = []
    for (threshold, target), ap in results.items():
        rows.append(dict(replicate=replicate, threshold=threshold, target=target, **ap,
                         area_over_base=ap["mean_area"]-ap["base"], area_over_count=ap["mean_area"]-ap["any"],
                         count_after_area=ap["mean_plus_any"]-ap["mean_area"]))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draws", type=int, default=500)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--out", type=Path, default=ROOT / "results/area-refit.csv")
    args = parser.parse_args()
    fetch()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if args.out.exists():
        saved = pd.read_csv(args.out)
        assert not saved.duplicated(["replicate", "threshold", "target"]).any()
        assert (saved.groupby("replicate").size() == 6).all()
        done = set(saved.replicate)
    tasks = [i for i in range(-1, args.draws) if i not in done]
    with ProcessPoolExecutor(max_workers=args.jobs, initializer=initialize) as pool:
        for rows in pool.map(evaluate, tasks):
            pd.DataFrame(rows).to_csv(args.out, mode="a", header=not args.out.exists(), index=False, float_format="%.12g")
            if rows[0]["replicate"] % 20 == 0:
                print("Finished", rows[0]["replicate"], flush=True)
    result = pd.read_csv(args.out)
    print(result.query("replicate >= 0").groupby(["threshold", "target"])[
          ["area_over_base", "area_over_count", "count_after_area"]].quantile([.025, .5, .975]))


if __name__ == "__main__":
    main()
