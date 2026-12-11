"""Compare opposite directions and opposite sides among anatomically matched pairs."""
import runpy
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from analyze import save_table
from cohort import metadata
from fetch import ROOT, CACHE, fetch
from uncertainty import bootstrap_predictions, family_indices


def match_rows(frame, map_pair):
    lookup = {(a, b): i for i, (a, b) in enumerate(zip(frame.pre, frame.post))}
    pairs = []
    for old, i in lookup.items():
        other = map_pair(*old)
        j = lookup.get(other)
        if j is None or j <= i:
            continue
        assert map_pair(*other) == old
        assert frame.group.iat[i] == frame.group.iat[j]
        assert frame.fold.iat[i] == frame.fold.iat[j]
        pairs.append((i, j))
    left, right = np.asarray(pairs).T
    return left, right


def family_weights(frame, draws=10000):
    # Inside these comparisons both edges have the same two endpoint families.
    names, a, b = family_indices(frame)
    n = len(names)
    copies = np.random.default_rng(20261223).multinomial(n, np.full(n, 1/n), size=draws)
    return copies[:, a] * np.where(a == b, 1, copies[:, b])


def compare_scores(left, right, y_left, y_right, score_cols):
    discordant = y_left != y_right
    expected = np.where(y_left[discordant] > y_right[discordant], 1, -1)
    block_weights = family_weights(left.loc[discordant])
    rows = []
    for key, col in score_cols.items():
        differences = (left[col].to_numpy()[discordant] - right[col].to_numpy()[discordant]) * expected
        sign = np.sign(differences)
        wins, ties, losses = (int((sign == x).sum()) for x in (1, 0, -1))
        values = (sign + 1) / 2
        sums = block_weights.sum(axis=1)
        sampled = (block_weights[sums > 0] @ values) / sums[sums > 0]
        lo, hi = np.quantile(sampled, [.025, .975])
        rows.append(dict(feature=key, matched_pairs=len(left), discordant=int(discordant.sum()), higher_for_positive=wins,
                         tied=ties, lower_for_positive=losses, concordance=values.mean(), lo95=lo, hi95=hi))
    return rows


def main():
    fetch()
    # This function verifies the digest of the exact metadata module before use.
    metadata()
    contra = runpy.run_path(str(CACHE / "src/data/neuron_info.py"))["contralateral"]
    out = ROOT / "results"
    frame = pd.read_csv(out / "pairs.csv.gz")
    area = pd.read_csv(out / "area-predictions.csv.gz")
    n2u = pd.read_csv(out / "n2u-labels.csv.gz")
    f = frame.merge(n2u, on=["pre", "post"], validate="one_to_one")
    area_cols = [k for k in area if k in ("pre", "post", "log_mean_area", "large_count") or "_mean_area_" in k]
    f = f.merge(area[area_cols], on=["pre", "post"], validate="one_to_one")
    comparisons, partner = [], []
    for anatomy, rule in [("reverse", lambda a, b: (b, a)), ("mirror", lambda a, b: (contra(a), contra(b)))]:
        a, b = match_rows(f, rule)
        left, right = f.iloc[a].reset_index(drop=True), f.iloc[b].reset_index(drop=True)
        for t in (1, 2):
            for target in ("D7_and_D8", "Cook_N2U", "White_Durbin_N2U"):
                col = f"y{t}" if target == "D7_and_D8" else target
                cutoff = 1 if target == "D7_and_D8" else t
                ya, yb = (left[col] >= cutoff).to_numpy(dtype=int), (right[col] >= cutoff).to_numpy(dtype=int)
                scores = {"birth_area": "area1", "any_count": "contact_count", "large_count": "large_count",
                          "mean_area": "log_mean_area"}
                if anatomy == "reverse":
                    for h in ("early", "matched"):
                        for feature in ("base", "contact", "mean_area"):
                            scores[h + "_" + feature] = f"p_{h}_{feature}_{t}"
                for row in compare_scores(left, right, ya, yb, scores):
                    comparisons.append(dict(anatomy=anatomy, target=target, threshold=t, **row))
                if anatomy != "reverse":
                    continue
                # At least one direction is positive in both adults (primary target).
                y = np.maximum(ya, yb)
                for h in ("early", "matched"):
                    columns = [f"p_{h}_{feat}_{t}" for feat in ("base", "contact", "mean_area")]
                    ranks = [np.maximum(left[k], right[k]).to_numpy() for k in columns]
                    ap = [average_precision_score(y, x) for x in ranks]
                    draws = bootstrap_predictions(left, y, ranks, 4000, 20261223)
                    for j, new in [(1, "any_count"), (2, "mean_area")]:
                        lo, hi = np.quantile(draws[:, j]-draws[:, 0], [.025, .975])
                        partner.append(dict(target=target, threshold=t, horizon=h, feature=new, dyads=len(left),
                                            positive=int(y.sum()), base_AP=ap[0], contact_AP=ap[j], delta_AP=ap[j]-ap[0],
                                            lo95=lo, hi95=hi))
    save_table(pd.DataFrame(comparisons), out / "paired-anatomy.csv")
    save_table(pd.DataFrame(partner), out / "undirected-partners.csv")
    print(pd.DataFrame(comparisons).query("target=='D7_and_D8' and threshold==1").to_string(index=False))


if __name__ == "__main__":
    main()
