"""Refit one-site larval surrogate models under endpoint-family resampling."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from fetch import ROOT
from juvenile_predict import juvenile_training_frame
from models import EARLY, SEED
from refit import BootstrapDesign


def initialize():
    global DESIGN, TARGETS, FROZEN, HORIZONS, THREADS
    THREADS = threadpool_limits(limits=1)
    warnings.filterwarnings("ignore", category=FutureWarning, module=r"sklearn\.linear_model\._logistic")
    frame, extra = juvenile_training_frame()
    DESIGN = BootstrapDesign(frame)
    # The two juvenile labels still define strata exactly as in the frozen fit.
    DESIGN.outcomes = {1: frame.y1.to_numpy()}
    HORIZONS = {"early": EARLY, "matched": EARLY + extra}
    folder = ROOT / "results"
    FROZEN = pd.read_csv(folder / "juvenile-only-predictions.csv.gz")
    adults = pd.read_csv(folder / "pairs.csv.gz", usecols=["pre", "post", "y1"])
    external = pd.read_csv(folder / "n2u-labels.csv.gz")
    for table in (FROZEN, adults, external):
        assert frame[["pre", "post"]].equals(table[["pre", "post"]])
    TARGETS = {
        "D5_and_D6": frame.y1.to_numpy(),
        "D7_and_D8": adults.y1.to_numpy(),
        "Cook_N2U": (external.Cook_N2U >= 1).astype(int).to_numpy(),
        "White_Durbin_N2U": (external.White_Durbin_N2U >= 1).astype(int).to_numpy()
    }


def simulate(replicate):
    weights = np.ones(len(DESIGN.a), dtype=int)
    if replicate >= 0:
        seed = np.random.SeedSequence([SEED, 712, replicate])
        size = len(DESIGN.names)
        copies = np.random.default_rng(seed).multinomial(size, np.full(size, 1 / size))
        weights = copies[DESIGN.a] * np.where(DESIGN.a == DESIGN.b, 1, copies[DESIGN.b])
    rows = []
    for horizon, baseline in HORIZONS.items():
        fitted = {}
        for feature in ("base", "any_contact", "large_contact"):
            cols = baseline + ([] if feature == "base" else [feature])
            fitted[feature] = DESIGN.fit_pair(cols, weights)[1]
            if replicate == -1:
                np.testing.assert_allclose(fitted[feature], FROZEN[f"p_{horizon}_{feature}_1"], rtol=0, atol=2e-5)
        for name, target in TARGETS.items():
            ap = {key: average_precision_score(target, prob, sample_weight=weights) for key, prob in fitted.items()}
            rows.append(dict(replicate=replicate, horizon=horizon, target=name, base_AP=ap["base"],
                             any_AP=ap["any_contact"], large_AP=ap["large_contact"],
                             any_delta=ap["any_contact"] - ap["base"], large_delta=ap["large_contact"] - ap["base"]))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draws", type=int, default=500)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--out", type=Path, default=ROOT / "results/juvenile-refit.csv")
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    completed = set()
    if args.out.exists():
        saved = pd.read_csv(args.out)
        assert not saved.duplicated(["replicate", "horizon", "target"]).any()
        assert (saved.groupby("replicate").size() == 8).all()
        completed = set(saved.replicate)
    tasks = [i for i in range(-1, args.draws) if i not in completed]
    with ProcessPoolExecutor(max_workers=args.jobs, initializer=initialize) as pool:
        for rows in pool.map(simulate, tasks):
            pd.DataFrame(rows).to_csv(args.out, mode="a", header=not args.out.exists(), index=False, float_format="%.12g")
            if rows[0]["replicate"] % 20 == 0:
                print("Finished", rows[0]["replicate"], flush=True)
    result = pd.read_csv(args.out)
    print(result.query("replicate >= 0").groupby(["horizon", "target"])[["any_delta", "large_delta"]].quantile([.025, .5, .975]))


if __name__ == "__main__":
    main()
