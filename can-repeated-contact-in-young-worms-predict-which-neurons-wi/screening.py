"""Tabulate contact-frequency strata and simple shortlist tradeoffs."""
import numpy as np
import pandas as pd

from analyze import save_table
from fetch import ROOT
from uncertainty import family_indices


def weighted_summaries(frame, outcomes, draws=4000):
    names, a, b = family_indices(frame)
    rng = np.random.default_rng(20261223)
    n = len(names)
    count = frame.contact_count.to_numpy()
    assert set(count) == set(range(6))
    by_bin = np.eye(6)[count]
    numerators = {label: by_bin * y[:, None] for label, y in outcomes.items()}
    blocks = []
    for start in range(0, draws, 100):
        size = min(100, draws-start)
        copies = rng.multinomial(n, np.full(n, 1/n), size=size)
        weights = copies[:, a] * np.where(a == b, 1, copies[:, b])
        nbin = weights @ by_bin
        totals = np.cumsum(nbin[:, ::-1], axis=1)[:, ::-1]
        stats = {}
        for name, counts in numerators.items():
            positives = np.cumsum((weights @ counts)[:, ::-1], axis=1)[:, ::-1]
            stats[name] = (positives / totals, positives / positives[:, :1])
        blocks.append(stats)
    return {name: [np.concatenate([v[name][i] for v in blocks]) for i in (0, 1)] for name in outcomes}


def main():
    out = ROOT / "results"
    f = pd.read_csv(out / "pairs.csv.gz")
    n = pd.read_csv(out / "n2u-labels.csv.gz")
    f = f.merge(n, on=["pre", "post"], validate="one_to_one")
    labels = {}
    for t in (1, 2):
        labels[f"D7_and_D8_{t}"] = f[f"y{t}"].to_numpy()
        for target in ("Cook_N2U", "White_Durbin_N2U"):
            labels[f"{target}_{t}"] = (f[target] >= t).astype(int).to_numpy()
    draws = weighted_summaries(f, labels)
    totals, screening = [], []
    for label, y in labels.items():
        target, t = label.rsplit("_", 1)
        for k in range(6):
            exact = f.contact_count.to_numpy() == k
            retained = f.contact_count.to_numpy() >= k
            totals.append(dict(target=target, site_threshold=t, touches=k, directions=sum(exact),
                               positives=sum(y[exact]), observed_rate=y[exact].mean()))
            precision_ci, recall_ci = [np.quantile(s[:, k], [.025, .975]) for s in draws[label]]
            screening.append(dict(target=target, site_threshold=t, minimum_touches=k, eligible=len(y), retained=sum(retained),
                                  fraction_screened_out=1-retained.mean(), positives_retained=sum(y[retained]),
                                  all_positives=sum(y), precision=y[retained].mean(), recall=sum(y[retained])/sum(y),
                                  precision_lo95=precision_ci[0], precision_hi95=precision_ci[1],
                                  recall_lo95=recall_ci[0], recall_hi95=recall_ci[1]))
    save_table(pd.DataFrame(totals), out / "frequency-strata.csv")
    save_table(pd.DataFrame(screening), out / "frequency-screen.csv")
    print(pd.DataFrame(screening).query("site_threshold=='1' and minimum_touches>=4").to_string(index=False))


if __name__ == "__main__":
    main()
