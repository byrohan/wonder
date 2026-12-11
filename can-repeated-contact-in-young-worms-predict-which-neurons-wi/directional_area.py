"""Test whether each endpoint's share of contact adds directional information."""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from cohort import make_cohort, membrane_contacts
from fetch import ROOT, fetch
from models import EARLY, LATER, SEED, nested_scores, split_rows
from paired_anatomy import family_weights, match_rows
from uncertainty import bootstrap_predictions


def features(frame):
    names = sorted(set(frame.pre) | set(frame.post))
    ix = {name: k for k, name in enumerate(names)}
    ia, ib = frame.pre.map(ix).to_numpy(), frame.post.map(ix).to_numpy()
    pre_shares, post_shares, pre_ranks, post_ranks, symmetric = [], [], [], [], []
    for stage in range(2, 7):
        matrix = membrane_contacts(stage).loc[names, names].to_numpy(dtype=float).copy()
        np.fill_diagonal(matrix, 0.)
        totals = matrix.sum(axis=1)
        area = matrix[ia, ib]
        assert np.all(totals > 0)
        pre_shares.append(area/totals[ia])
        post_shares.append(area/totals[ib])
        symmetric.append(area/np.sqrt(totals[ia]*totals[ib]))
        contacts = pd.DataFrame(matrix).replace(0, np.nan)
        # A strongest partner scores one and no contact scores zero.
        neighbor_rank = contacts.rank(axis=1, pct=True, method="average").fillna(0).to_numpy()
        pre_ranks.append(neighbor_rank[ia, ib])
        post_ranks.append(neighbor_rank[ib, ia])
    frame["relative_area"] = np.log1p(10000*np.mean(symmetric, axis=0))
    a, b = [np.log1p(10000*np.mean(scores, axis=0)) for scores in (pre_shares, post_shares)]
    frame["share_asymmetry"] = a-b
    a, b = np.mean(pre_ranks, axis=0), np.mean(post_ranks, axis=0)
    frame["rank_symmetric"] = (a+b)/2
    frame["rank_asymmetry"] = a-b
    return frame


def main():
    fetch()
    out = ROOT / "results"
    f, _ = make_cohort()
    f = features(f)
    ext = pd.read_csv(out / "n2u-labels.csv.gz")
    known = pd.read_csv(out / "area-predictions.csv.gz")
    for table in (ext, known):
        assert f[["pre", "post"]].equals(table[["pre", "post"]])
    np.testing.assert_allclose(f.relative_area, known.log_mean_share, atol=1e-10)
    outer = split_rows(f, 5, SEED)
    for k, (_, indices) in enumerate(outer):
        f.loc[indices, "fold"] = k
    left, right = match_rows(f, lambda a, b: (b, a))
    for col in ("share_asymmetry", "rank_asymmetry"):
        np.testing.assert_allclose(f[col].to_numpy()[left], -f[col].to_numpy()[right], atol=1e-13)
    predictions = f[["pre", "post", "relative_area", "share_asymmetry", "rank_symmetric", "rank_asymmetry"]].copy()
    contrasts, direction = [], []
    for t in (1, 2):
        y0 = f[f"y{t}"].to_numpy()
        targets = {"D7_and_D8": y0, "Cook_N2U": (ext.Cook_N2U >= t).astype(int).to_numpy(),
                   "White_Durbin_N2U": (ext.White_Durbin_N2U >= t).astype(int).to_numpy()}
        for horizon, cols in [("early", EARLY), ("matched", EARLY + LATER)]:
            scores = {"relative": known[f"p_{horizon}_relative_{t}"].to_numpy()}
            for name, extra in [("relative_signed", ["relative_area", "share_asymmetry"]),
                                ("rank", ["rank_symmetric"]), ("rank_signed", ["rank_symmetric", "rank_asymmetry"])]:
                scores[name], _ = nested_scores(f, y0, cols + extra, outer)
                predictions[f"p_{horizon}_{name}_{t}"] = scores[name]
            keys = list(scores)
            for target, y in targets.items():
                ap = [average_precision_score(y, s) for s in scores.values()]
                sims = bootstrap_predictions(f, y, list(scores.values()), 4000, SEED+13)
                unequal = y[left] != y[right]
                yes = np.where(y[left[unequal]], left[unequal], right[unequal])
                no = np.where(y[left[unequal]], right[unequal], left[unequal])
                weights = family_weights(f.iloc[yes])
                weights = weights[weights.sum(axis=1)>0]
                denom = weights.sum(axis=1)
                for first, second in (("relative", "relative_signed"), ("rank", "rank_signed")):
                    i, j = keys.index(first), keys.index(second)
                    lo, hi = np.quantile(sims[:, j]-sims[:, i], [.025,.975])
                    shared = dict(target=target, horizon=horizon, threshold=t, first=first, second=second)
                    contrasts.append(dict(**shared, first_AP=ap[i], second_AP=ap[j], delta_AP=ap[j]-ap[i], lo95=lo, hi95=hi))
                    outcomes = [(np.sign(scores[v][yes]-scores[v][no])+1)/2 for v in (first, second)]
                    gain = outcomes[1] - outcomes[0]
                    lo, hi = np.quantile((weights @ gain)/denom, [.025, .975])
                    direction.append(dict(**shared, discordant=len(yes), first_accuracy=outcomes[0].mean(),
                                          second_accuracy=outcomes[1].mean(), delta_accuracy=gain.mean(),
                                          lower_to_higher=sum(gain>0), higher_to_lower=sum(gain<0), lo95=lo, hi95=hi))
    save_table(pd.DataFrame(contrasts), out / "endpoint-share-comparisons.csv")
    save_table(pd.DataFrame(direction), out / "endpoint-share-direction.csv")
    save_table(predictions, out / "endpoint-share-predictions.csv.gz")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
