"""Enumerate every deterministic ranking based only on the six contact counts."""
from itertools import permutations, product
import numpy as np
import pandas as pd

from analyze import save_table
from fetch import ROOT


def weak_orders():
    # A weak order is an ordered partition. Within a tied block counts are
    # interchangeable. Requiring increasing labels within each block eliminates
    # duplicates, including the one-block constant prediction.
    orders = []
    for perm in permutations(range(6)):
        for breaks in product((False, True), repeat=5):
            if any(not split and a > b for a,b,split in zip(perm, perm[1:], breaks)):
                continue
            blocks = [[perm[0]]]
            for value, split in zip(perm[1:], breaks):
                if split:
                    blocks.append([])
                blocks[-1].append(value)
            orders.append(tuple(tuple(block) for block in blocks))
    assert len(set(orders)) == len(orders) == 4683
    return orders


def ap(groups, total, positive):
    cumulative = hits = 0
    weighted = 0.
    for group in groups:
        idx = list(group)
        yes = positive[idx].sum()
        cumulative += total[idx].sum()
        hits += yes
        weighted += yes*hits/cumulative
    return weighted/positive.sum()


def main():
    folder = ROOT / "results"
    strata = pd.read_csv(folder / "frequency-strata.csv")
    all_orders = weak_orders()
    monotone = tuple((i,) for i in range(5, -1, -1))
    output = []
    for (target, threshold), f in strata.groupby(["target","site_threshold"]):
        f = f.sort_values("touches")
        assert list(f.touches) == list(range(6))
        total, positive = f.directions.to_numpy(), f.positives.to_numpy()
        scores = np.array([ap(groups, total, positive) for groups in all_orders])
        best = int(np.argmax(scores))
        output.append(dict(target=target, threshold=threshold, directions=total.sum(), positives=positive.sum(),
                           prevalence=positive.sum()/total.sum(), observed_monotone_AP=ap(monotone,total,positive),
                           oracle_count_only_AP=scores[best], optimal_order=str(all_orders[best]),
                           weak_orders=len(all_orders)))
    save_table(pd.DataFrame(output), folder / "count-only-limit.csv")
    print(pd.DataFrame(output).to_string(index=False))


if __name__ == "__main__":
    main()
