"""Evaluate frozen larval features and synapse scores against held-out geometry."""
import os
import shutil
import ssl
import urllib.request

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score
import certifi

from analyze import save_table
from cohort import membrane_contacts
from fetch import ROOT, fetch, sha256
from uncertainty import bootstrap_predictions


BOOK_URL = "https://www.wormwiring.org/si/Adult%20and%20L4%20nerve%20ring%20neighbors.xlsx"
BOOK_DIGEST = "11e1ad438bffd1b0a7727639f55e70f0c7fa44a6859a9dbe775cc67df0819dd5"


def neighbor_book():
    path = ROOT / "cache/nerve-ring-neighbors.xlsx"
    if path.exists() and sha256(path) == BOOK_DIGEST:
        return path
    temp = path.with_suffix(".part")
    context = ssl.create_default_context(cafile=os.environ.get("SSL_CERT_FILE") or certifi.where())
    with urllib.request.urlopen(BOOK_URL, timeout=60, context=context) as response, temp.open("wb") as out:
        shutil.copyfileobj(response, out)
    if sha256(temp) != BOOK_DIGEST:
        raise ValueError("WormWiring workbook changed")
    temp.replace(path)
    return path


def extract_geometry(frame):
    fetch(manifest_name="adult-contact-sha256.json")
    matrices = {"D8": membrane_contacts(8)}
    for key, sheet in [("N2U", "adult nerve ring neighbors"), ("JSH_L4", "L4 nerve ring neighbors")]:
        matrices[key] = pd.read_excel(neighbor_book(), sheet_name=sheet, index_col=0)
    names = sorted(set(frame.pre) | set(frame.post))
    indices = {name: k for k, name in enumerate(names)}
    pre = frame.pre.map(indices).to_numpy()
    post = frame.post.map(indices).to_numpy()
    for key, matrix in matrices.items():
        assert matrix.index.is_unique and matrix.columns.is_unique
        assert set(names) <= set(matrix.index) & set(matrix.columns)
        mat = matrix.loc[names, names].fillna(0).to_numpy(dtype=float)
        assert np.isfinite(mat).all() and (mat >= 0).all() and (mat.sum(axis=1) > 0).all()
        np.testing.assert_array_equal(mat, mat.T)
        frame[key] = mat[pre, post]
    return frame


def geometric_outcomes(frame):
    # A physical contact has no direction. Keep one entry per physical pair.
    keys = [tuple(sorted((a, b))) for a, b in zip(frame.pre, frame.post)]
    f = frame.assign(dyad=keys).drop_duplicates("dyad").reset_index(drop=True)
    scores = dict(birth_area=f.area1.to_numpy(), any_count=f.contact_count.to_numpy(),
                  latest_area=f.area6.to_numpy(), mean_area=f[[f"area{i}" for i in range(2, 7)]].mean(axis=1).to_numpy())
    rows = []
    for target in ("D8", "N2U", "JSH_L4"):
        y = (f[target] > 0).astype(int).to_numpy()
        draws = bootstrap_predictions(f, y, list(scores.values()), 4000, 20261223)
        ap = [average_precision_score(y, x) for x in scores.values()]
        for i, (key, score) in enumerate(scores.items()):
            low, high = np.quantile(draws[:, i] - draws[:, 0], [.025, .975])
            rows.append(dict(target=target, feature=key, physical_pairs=len(y), adult_or_L4_contacts=sum(y),
                             prevalence=y.mean(), AP=ap[i], AUC=roc_auc_score(y, score),
                             spearman_with_continuous_area=spearmanr(score, f[target]).statistic,
                             delta_AP_vs_birth_area=ap[i]-ap[0], delta_lo95=low, delta_hi95=high))
    return pd.DataFrame(rows)


def conditioned_synapses(frame):
    rows = []
    for annotation, geom in [("D7_and_D8", "D8"), ("Cook_N2U", "N2U"), ("White_Durbin_N2U", "N2U")]:
        for accessible in (False, True):
            f = frame.loc[frame[geom] > 0].copy() if accessible else frame
            for threshold in (1, 2):
                y = f[f"y{threshold}"] if annotation == "D7_and_D8" else f[annotation] >= threshold
                y = y.astype(int).to_numpy()
                for horizon in ("early", "matched"):
                    keys = ("base", "any", "mean_area")
                    scores = [f[f"p_{horizon}_{k}_{threshold}"].to_numpy() for k in keys]
                    draws = bootstrap_predictions(f, y, scores, 4000, 20261223)
                    ap = [average_precision_score(y, v) for v in scores]
                    for i, j in ((0, 1), (0, 2), (1, 2)):
                        lo, hi = np.quantile(draws[:, j]-draws[:, i], [.025,.975])
                        rows.append(dict(target=annotation, geometry=geom, adult_contact_required=accessible,
                                         threshold=threshold, baseline=horizon, first=keys[i], second=keys[j],
                                         directions=len(f), positives=y.sum(), first_AP=ap[i], second_AP=ap[j],
                                         delta_AP=ap[j]-ap[i], lo95=lo, hi95=hi))
    return pd.DataFrame(rows)


def main():
    out = ROOT / "results"
    f = pd.read_csv(out / "pairs.csv.gz")
    p = pd.read_csv(out / "area-predictions.csv.gz")
    n = pd.read_csv(out / "n2u-labels.csv.gz")
    for table in (p, n):
        assert table[["pre", "post"]].equals(f[["pre", "post"]])
    f = f.merge(p[[c for c in p if c in ("pre", "post") or c.startswith("p_") and c not in f]],
                on=["pre", "post"], validate="one_to_one").merge(n, on=["pre", "post"], validate="one_to_one")
    f = extract_geometry(f)
    save_table(f[["pre", "post", "D8", "N2U", "JSH_L4"]], out / "held-out-geometry.csv.gz")
    geometry = geometric_outcomes(f)
    conditioned = conditioned_synapses(f)
    save_table(geometry, out / "geometry-scores.csv")
    save_table(conditioned, out / "geometry-conditioned-synapses.csv")
    print(geometry.to_string(index=False))
    print(conditioned.query("threshold==1 and baseline=='early' and first=='base'").to_string(index=False))


if __name__ == "__main__":
    main()
