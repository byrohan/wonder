"""Rebuild the primary fit from publication tables with a separate Newton solver."""
from collections import Counter
import runpy
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.linalg import solve
from scipy.special import expit
from sklearn.model_selection import StratifiedGroupKFold
from threadpoolctl import threadpool_limits

from analyze import save_table
from fetch import CACHE, ROOT, fetch
from verify import read_contacts_excel, read_synapse_table, reference_ap


C_GRID = (.01, .1, 1., 10.)
SEED = 20261210


def recover():
    fetch()
    fetch(manifest_name="checks-sha256.json")
    areas = read_contacts_excel()
    chem = read_synapse_table()
    rules = runpy.run_path(str(CACHE / "src/data/neuron_info.py"))
    info = {}
    for cls in rules["neuron_list"]:
        if rules["in_brain"](cls) and rules["is_neuron"](cls):
            for n in rules["class_members"](cls):
                info[n] = (cls, rules["ntype"](n), rules["npair"](n))
    incoming, outgoing = Counter(), Counter()
    for (stage, a, b), v in chem.items():
        if stage == "Dataset1" and a != b and a in info and b in info:
            incoming[b] += v
            outgoing[a] += v
    rows = []
    for (a, b), birth_area in sorted(areas[1].items()):
        if chem.get(("Dataset1", a, b), 0):
            continue
        forward = [chem.get((f"Dataset{i}", a, b), 0) for i in range(1, 9)]
        reverse = [chem.get((f"Dataset{i}", b, a), 0) for i in range(1, 7)]
        later_areas = np.array([areas[i].get((a, b), 0) for i in range(2, 7)])
        row = dict(pre=a, post=b, group="|".join(sorted([info[a][2], info[b][2]])),
                   pre_class=info[a][0], post_class=info[b][0], types=info[a][1]+">"+info[b][1],
                   birth=np.log(birth_area), pre_out=np.log1p(outgoing[a]), post_in=np.log1p(incoming[b]),
                   rev1=np.log1p(reverse[0]), fwd2=np.log1p(forward[1]), rev2=np.log1p(reverse[1]),
                   fwd_freq=np.count_nonzero(forward[2:6]), fwd_total=np.log1p(sum(forward[2:6])),
                   rev_freq=np.count_nonzero(reverse[2:6]), rev_total=np.log1p(sum(reverse[2:6])),
                   count=np.count_nonzero(later_areas), mean_area=np.log1p(later_areas.mean()/10000),
                   y1=int(min(forward[6:8]) >= 1), y2=int(min(forward[6:8]) >= 2))
        rows.append(row)
    f = pd.DataFrame(rows)
    saved = pd.read_csv(ROOT / "results/pairs.csv.gz")
    assert f[["pre", "post", "group", "y1", "y2"]].equals(saved[["pre", "post", "group", "y1", "y2"]])
    np.testing.assert_allclose(f.pre_out, saved.birth_log_out, atol=1e-10)
    np.testing.assert_allclose(f.post_in, saved.birth_log_in, atol=1e-10)
    f["fold"] = saved.fold
    return f


def design(frame, numeric, train, test):
    raw = frame[numeric].to_numpy(dtype=float)
    center = raw[train].mean(axis=0)
    scale = raw[train].std(axis=0)
    scale[scale < 1e-12] = 1
    parts = [sparse.csr_matrix(np.ones((len(frame), 1))), sparse.csr_matrix((raw-center)/scale)]
    for name in ("pre_class", "post_class", "types"):
        vocab = {s: i for i, s in enumerate(sorted(frame[name].iloc[train].unique()))}
        encoded = frame[name].map(vocab)
        present = np.flatnonzero(encoded.notna())
        parts.append(sparse.csr_matrix((np.ones(len(present)), (present, encoded.iloc[present].astype(int))),
                                       shape=(len(frame), len(vocab))))
    matrix = sparse.hstack(parts, format="csr")
    return matrix[train], matrix[test]


def newton(x, y, c):
    beta = np.zeros(x.shape[1])
    for _ in range(50):
        z = x @ beta
        p = expit(z)
        grad = x.T @ (p-y) + beta / c
        if np.max(np.abs(grad)) < 1e-7:
            break
        hess = (x.T @ x.multiply((p*(1-p))[:, None])).toarray()
        hess[np.diag_indices_from(hess)] += 1/c
        step = solve(hess, grad, assume_a="pos")
        current = np.sum(np.logaddexp(0, z) - y*z) + (beta @ beta)/(2*c)
        fraction = 1.
        while fraction > 1e-8:
            candidate = beta - fraction*step
            trial = x @ candidate
            value = np.sum(np.logaddexp(0, trial) - y*trial) + candidate@candidate/(2*c)
            if value <= current + 1e-10:
                break
            fraction *= .5
        beta = candidate
    if np.max(np.abs(x.T @ (expit(x @ beta)-y)+beta/c)) > 2e-5:
        raise RuntimeError("Newton solver failed its gradient check")
    return beta


def main():
    f = recover()
    folder = ROOT / "results"
    published = pd.read_csv(folder / "area-predictions.csv.gz")
    original_tuning = pd.read_csv(folder / "inner-tuning.csv")
    reference_fits, scores, trace = [], [], []
    early = ["birth", "pre_out", "post_in", "rev1", "fwd2", "rev2"]
    late = ["fwd_freq", "fwd_total", "rev_freq", "rev_total"]
    for horizon, cols in [("early", early), ("matched", early+late)]:
        for name, extra in [("base", []), ("any", ["count"]), ("mean_area", ["mean_area"])]:
            preds = np.full((2, len(f)), np.nan)
            for k in range(5):
                train = np.flatnonzero(f.fold != k)
                test = np.flatnonzero(f.fold == k)
                assert set(f.group.iloc[train]).isdisjoint(f.group.iloc[test])
                folds = StratifiedGroupKFold(n_splits=4, shuffle=True, random_state=SEED+101+k)
                inner = list(folds.split(train, (f.y1+f.y2).iloc[train], f.group.iloc[train]))
                inner_data = [(train[i], train[j], *design(f, cols+extra, train[i], train[j])) for i,j in inner]
                x, z = design(f, cols+extra, train, test)
                for t in (1, 2):
                    y = f[f"y{t}"].to_numpy()
                    choices = []
                    for c in C_GRID:
                        aps = [reference_ap(y[j], expit(v @ newton(u, y[i], c))) for i, j, u, v in inner_data]
                        choices.append(np.mean(aps))
                    c = C_GRID[int(np.argmax(choices))]
                    preds[t-1, test] = expit(z @ newton(x, y[train], c))
                    trace.append(dict(horizon=horizon, features=name, threshold=t, fold=k, C=c))
                    if name in ("base", "any"):
                        method = "base" if name == "base" else "contact"
                        prior = original_tuning.query("baseline==@horizon and model==@method and threshold==@t and outer_fold==@k")
                        reference_fits.append(c == prior.C.item())
            for t in (1, 2):
                assert np.isfinite(preds[t-1]).all()
                y = f[f"y{t}"].to_numpy()
                prior = published[f"p_{horizon}_{name}_{t}"].to_numpy()
                ap = reference_ap(y, preds[t-1])
                reference = reference_ap(y, prior)
                scores.append(dict(horizon=horizon, threshold=t, features=name, alternative_AP=ap, published_AP=reference,
                                   difference=ap-reference, max_score_difference=np.max(np.abs(preds[t-1]-prior)),
                                   mean_score_difference=np.mean(np.abs(preds[t-1]-prior))))
            print("Checked", horizon, name, flush=True)
    result = pd.DataFrame(scores)
    save_table(result, folder / "alternate-fit-scores.csv")
    save_table(pd.DataFrame(trace), folder / "alternate-fit-tuning.csv")
    print(result.to_string(index=False))
    print("Matching published penalty choices", sum(reference_fits), "of", len(reference_fits))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
