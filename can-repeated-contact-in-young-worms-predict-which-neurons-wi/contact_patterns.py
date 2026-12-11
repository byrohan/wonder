"""Test developmental order, nonlinear contact counts and the persistent subset."""
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

from analyze import save_table
from cohort import make_cohort
from fetch import ROOT, fetch
from models import CAT, EARLY, LATER, SEED, nested_scores, split_rows
from uncertainty import bootstrap_predictions


def main():
    fetch()
    out = ROOT / "results"
    f, _ = make_cohort()
    geometry = pd.read_csv(out / "area-predictions.csv.gz")
    ext = pd.read_csv(out / "n2u-labels.csv.gz")
    for other in (geometry, ext):
        assert f[["pre", "post"]].equals(other[["pre", "post"]])
    flags = []
    for i in range(2, 7):
        flag = f"touch_D{i}"
        f[flag] = (f[f"area{i}"] > 0).astype(int)
        flags.append(flag)
    f["pattern"] = f[flags].astype(str).agg("".join, axis=1)
    f["count_as_category"] = f.contact_count.astype(str)
    f["mean_area"] = np.log1p(f[[f"area{i}" for i in range(2, 7)]].mean(axis=1)/10000)
    f["trailing_run"] = np.cumprod(f[flags].to_numpy()[:, ::-1], axis=1).sum(axis=1)
    outer = split_rows(f, 5, SEED)
    totals = f.groupby("pattern").agg(directions=("y1", "size"), mean_touch_count=("contact_count", "mean"),
                                      adult_one=("y1", "sum"), adult_two=("y2", "sum")).reset_index()
    predictions = f[["pre", "post"]].copy()
    rows, strata = [], []
    for t in (1, 2):
        y_train = f[f"y{t}"].to_numpy()
        targets = {"D7_and_D8": y_train, "Cook_N2U": (ext.Cook_N2U >= t).astype(int).to_numpy(),
                   "White_Durbin_N2U": (ext.White_Durbin_N2U >= t).astype(int).to_numpy()}
        for horizon, baseline in [("early", EARLY), ("matched", EARLY+LATER)]:
            scores = {key: geometry[f"p_{horizon}_{key}_{t}"].to_numpy() for key in ("base", "any", "mean_area")}
            for name, numeric, categorical in [
                ("count_levels", [], ["count_as_category"]), ("stage_flags", flags, []),
                ("all_patterns", [], ["pattern"]), ("count_plus_recent_run", ["contact_count", "trailing_run"], []),
                ("area_plus_flags", ["mean_area"]+flags, [])
            ]:
                p, _ = nested_scores(f, y_train, baseline+numeric, outer, categorical=CAT+categorical)
                scores[name] = p
                predictions[f"p_{horizon}_{name}_{t}"] = p
            keys = list(scores)
            for target, y in targets.items():
                ap = {key: average_precision_score(y, s) for key, s in scores.items()}
                sims = bootstrap_predictions(f, y, list(scores.values()), 4000, SEED+13)
                comparisons = [("any", "count_levels"), ("any", "stage_flags"), ("any", "all_patterns"),
                               ("any", "count_plus_recent_run"), ("stage_flags", "mean_area"),
                               ("all_patterns", "mean_area"), ("mean_area", "area_plus_flags")]
                for first, second in comparisons:
                    dp = sims[:, keys.index(second)] - sims[:, keys.index(first)]
                    lo, hi = np.nanquantile(dp, [.025, .975])
                    rows.append(dict(target=target, horizon=horizon, threshold=t, first=first, second=second,
                                     first_AP=ap[first], second_AP=ap[second], delta_AP=ap[second]-ap[first],
                                     lo95=lo, hi95=hi))
                for name, mask in [("all_five", f.contact_count == 5), ("under_five", f.contact_count < 5)]:
                    ys = y[mask]
                    subset_scores = [scores[k][mask] for k in ("base", "any", "mean_area")]
                    arr = bootstrap_predictions(f.loc[mask], ys, subset_scores, 4000, SEED+13)
                    aps = [average_precision_score(ys, s) for s in subset_scores]
                    for j, method in ((1, "count"), (2, "mean_area")):
                        lo, hi = np.nanquantile(arr[:, j] - arr[:, 0], [.025, .975])
                        strata.append(dict(target=target, horizon=horizon, threshold=t, subset=name, pairs=sum(mask),
                                           positives=sum(ys), feature=method, base_AP=aps[0], extended_AP=aps[j],
                                           delta_AP=aps[j]-aps[0], lo95=lo, hi95=hi))
    save_table(predictions, out / "contact-pattern-predictions.csv.gz")
    save_table(pd.DataFrame(rows), out / "contact-pattern-comparisons.csv")
    save_table(pd.DataFrame(strata), out / "contact-pattern-strata.csv")
    save_table(totals, out / "contact-pattern-frequencies.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
