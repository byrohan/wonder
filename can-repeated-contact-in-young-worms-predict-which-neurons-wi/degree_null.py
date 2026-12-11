"""Test raw larval rankings against degree-preserving randomized adult graphs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from itertools import permutations
import json
import os
import subprocess

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score

from analyze import save_table
from fetch import ROOT


FEATURES = ["birth_area", "any_count", "mean_area"]


def compile_sampler():
    binary = ROOT / "cache/degree_swaps"
    binary.parent.mkdir(exist_ok=True)
    source = ROOT / "degree_swaps.cpp"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O2", str(source), "-o", str(binary)], check=True)
    return binary


def inputs(pre, post, stratum, y, ranks):
    n = int(max(max(pre), max(post)) + 1)
    stream = StringIO()
    stream.write(f"{n} {len(y)}\n")
    np.savetxt(stream, np.column_stack([pre, post, stratum, y, *ranks]), fmt="%d")
    return stream.getvalue()


def simulate(binary, data, stratified, burn, stride, draws, seed, kernel):
    result = subprocess.run([str(binary), str(int(stratified)), str(burn), str(stride), str(draws), str(seed), kernel],
                            input=data, capture_output=True, text=True, check=True)
    return pd.read_csv(StringIO(result.stdout))


def exact_small_graph(binary, kernel):
    # Every graph here is a matching. Enumerate all 24 possible states and
    # compare sample means against their exact averages, with many score ties.
    pre = np.repeat(np.arange(4), 4)
    post = np.tile(np.arange(4, 8), 4)
    strata = (pre % 2)*2 + (post % 2)
    y = (post == pre + 4).astype(int)
    scores = [((pre*3+post)%5), (pre == post-4).astype(int), ((pre-post)**2)%7]
    ranks = [rankdata(-s, method="max").astype(int) for s in scores]
    data = inputs(pre, post, strata, y, ranks)
    check = {}
    for strict in (False, True):
        targets = []
        for order in permutations(range(4, 8)):
            state = (post == np.array(order)[pre]).astype(int)
            if strict and not np.array_equal(np.bincount(strata, weights=y), np.bincount(strata, weights=state)):
                continue
            targets.append([average_precision_score(state, s) for s in scores])
        exact = np.mean(targets, axis=0)
        samples = simulate(binary, data, strict, 300, 10, 16000, 916, kernel).loc[:, FEATURES].mean().to_numpy()
        np.testing.assert_allclose(samples, exact, atol=.01, rtol=0)
        check[str(strict)] = {"states": len(targets), "exact": exact.tolist(), "sampled": samples.tolist()}
    return check


def split_rhat(series):
    half = series.shape[1] // 2
    chunks = np.concatenate([series[:, :half], series[:, -half:]])
    within = chunks.var(axis=1, ddof=1).mean()
    if within == 0:
        return 1.0 if chunks.var() == 0 else float("inf")
    variance = (half-1)/half*within + chunks.mean(axis=1).var(ddof=1)
    return np.sqrt(variance/within)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--chains", type=int, default=4)
    parser.add_argument("--burn", type=int, default=1200, help="Initial proposals per positive edge")
    parser.add_argument("--stride", type=int, default=60, help="Proposals per edge between samples")
    parser.add_argument("--strict-burn", type=int, default=30000, help="Burn-in proposals per edge in the stratified graph")
    parser.add_argument("--strict-stride", type=int, default=1000, help="Proposals per edge per stratified sample")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--kernel", choices=["swap", "trade"], default="swap")
    parser.add_argument("--trade-burn", type=int, default=120000, help="Initial strict trade attempts per neuron")
    parser.add_argument("--trade-stride", type=int, default=1000, help="Strict trade attempts per neuron per sample")
    parser.add_argument("--exact-only", action="store_true")
    args = parser.parse_args()
    binary = compile_sampler()
    small = exact_small_graph(binary, args.kernel)
    print("Checked exact small graphs", small, flush=True)
    if args.exact_only:
        return
    out = ROOT / "results"
    f = pd.read_csv(out / "pairs.csv.gz")
    ext = pd.read_csv(out / "n2u-labels.csv.gz")
    f = f.merge(ext, on=["pre", "post"], validate="one_to_one")
    names = sorted(set(f.pre) | set(f.post))
    indices = {name: i for i, name in enumerate(names)}
    pre, post = f.pre.map(indices).to_numpy(), f.post.map(indices).to_numpy()
    codes = pd.qcut(f.area1, 5, labels=False, duplicates="drop")
    strata = pd.MultiIndex.from_arrays([codes, f.type_pair, f.syn2 > 0]).factorize()[0]
    scores = [f.area1.to_numpy(), f.contact_count.to_numpy(),
              f[[f"area{i}" for i in range(2, 7)]].mean(axis=1).to_numpy()]
    ranks = [rankdata(-s, method="max").astype(int) for s in scores]
    summary, diagnostics, raw = [], [], []
    for t in (1, 2):
        for target in ("D7_and_D8", "Cook_N2U", "White_Durbin_N2U"):
            y = f[f"y{t}"].to_numpy() if target == "D7_and_D8" else (f[target] >= t).astype(int).to_numpy()
            data = inputs(pre, post, strata, y, ranks)
            observed = [average_precision_score(y, s) for s in scores]
            for strict in (False, True):
                scheme = "degrees_and_strata" if strict else "degrees"
                burn = args.strict_burn if strict else args.burn
                stride = args.strict_stride if strict else args.stride
                if args.kernel == "trade":
                    burn, stride = (args.trade_burn, args.trade_stride) if strict else (3000, 30)
                with ThreadPoolExecutor(max_workers=args.jobs) as pool:
                    chains = list(pool.map(lambda k: simulate(binary, data, strict, burn, stride,
                                                               args.draws, 20261223+k, args.kernel), range(args.chains)))
                params = dict(target=target, threshold=t, null=scheme, kernel=args.kernel)
                for chain_id, c in enumerate(chains):
                    raw.append(c.assign(chain=chain_id, **params))
                    diagnostics.append(dict(**params, chain=chain_id, burn=burn, stride=stride,
                                            scale="per_neuron" if args.kernel == "trade" else "per_positive_edge",
                                            acceptance=c.accepted.sum()/c.proposed.sum(),
                                            mean_observed_edges_retained=c.retained.mean()/y.sum(),
                                            first_quarter_area_AP=c.mean_area.iloc[:len(c)//4].mean(),
                                            last_quarter_area_AP=c.mean_area.iloc[-len(c)//4:].mean()))
                for key, actual in zip(FEATURES, observed):
                    arr = np.array([c[key] for c in chains])
                    lo, med, hi = np.quantile(arr, [.025, .5, .975])
                    ac = np.mean([np.corrcoef(a[:-1], a[1:])[0, 1] for a in arr])
                    tied = np.isclose(arr, actual, rtol=0, atol=2e-10)
                    summary.append(dict(**params, feature=key, edges=int(y.sum()), observed_AP=actual,
                                        null_median=med, null_lo95=lo, null_hi95=hi, observed_minus_median=actual-med,
                                        draws=arr.size, at_or_above_observed=int(((arr > actual) | tied).sum()),
                                        tied_with_observed=int(tied.sum()),
                                        split_rhat=split_rhat(arr), lag_one_autocorrelation=ac))
                print("Sampled", params, flush=True)
    prefix = "degree-null" if args.kernel == "swap" else "degree-trade"
    save_table(pd.concat(raw, ignore_index=True), out / f"{prefix}-draws.csv.gz")
    save_table(pd.DataFrame(summary), out / f"{prefix}-summary.csv")
    save_table(pd.DataFrame(diagnostics), out / f"{prefix}-diagnostics.csv")
    (out / f"{prefix}-small-graph.json").write_text(json.dumps(small, indent=2)+"\n")


if __name__ == "__main__":
    main()
