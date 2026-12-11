"""Check the published pair-level results using only the Python standard library."""
import csv
import gzip
import math
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

RESULTS = Path(__file__).resolve().parent / "results"


def read(name):
    path = RESULTS / name
    opener = gzip.open if name.endswith(".gz") else open
    with opener(path, "rt", newline="") as stream:
        return list(csv.DictReader(stream))


def keyed(name):
    rows = read(name)
    lookup = {(r["pre"], r["post"]): r for r in rows}
    assert len(rows) == len(lookup)
    return lookup


def average_precision(labels, scores):
    n = tp = 0
    contributions = []
    ordered = sorted(zip(scores, labels), key=lambda item: item[0], reverse=True)
    for _, entries in groupby(ordered, key=lambda item: item[0]):
        group = [hit for _, hit in entries]
        n += len(group)
        positive = sum(group)
        tp += positive
        contributions.append(positive * tp/n)
    return math.fsum(contributions)/tp


def close(actual, expected):
    if not math.isclose(actual, expected, rel_tol=0, abs_tol=1e-8):
        raise ValueError(f"Disagreement: computed {actual}, published {expected}")


def percentile(values, q):
    values = sorted(values)
    pos = (len(values)-1)*q
    lower = math.floor(pos)
    frac = pos-lower
    return values[lower]*(1-frac) + values[math.ceil(pos)]*frac


def check():
    pairs = keyed("pairs.csv.gz")
    area = keyed("area-predictions.csv.gz")
    external = keyed("mature-transfer-labels.csv.gz")
    assert pairs.keys() == area.keys() == external.keys()
    groups = defaultdict(set)
    labels = {1: [], 2: []}
    counts = Counter()
    physical = Counter()
    for (pre, post), r in pairs.items():
        assert pre != post and int(r["area1"]) > 0 and int(r["syn1"]) == 0
        assert r["group"] == "|".join(sorted([r["family_pre"], r["family_post"]]))
        groups[r["group"]].add(int(r["fold"]))
        touches = sum(int(r[f"area{i}"])>0 for i in range(2, 7))
        assert touches == int(r["contact_count"])
        physical[tuple(sorted((pre,post)))] += 1
        for t in (1, 2):
            y = int(min(int(r["adult7"]), int(r["adult8"])) >= t)
            assert y == int(r[f"y{t}"])
            labels[t].append(y)
            if t == 1:
                counts[touches, y] += 1
    assert max(map(len, groups.values())) == 1
    assert len(pairs) == 7889 and len(groups) == 1980 and len(physical) == 4224
    assert [sum(labels[t]) for t in (1, 2)] == [512, 232]
    assert counts[5, 1] == 472 and counts[5, 0]+counts[5, 1] == 4701
    print(f"{len(pairs):,} unique directions, {len(groups):,} groups, {sum(labels[1])} shared one-site connections")
    for r in read("summary.csv"):
        t, baseline = int(r["adult_threshold"]), r["baseline"]
        ap = []
        for method in ("base", "contact"):
            p = [float(row[f"p_{baseline}_{method}_{t}"]) for row in pairs.values()]
            ap.append(average_precision(labels[t], p))
        close(ap[0], float(r["base_AP"]))
        close(ap[1], float(r["contact_AP"]))
        close(ap[1]-ap[0], float(r["delta_AP"]))
        print(f"{baseline:7s} {t} site(s)   {ap[0]:.5f} to {ap[1]:.5f}   change {ap[1]-ap[0]:+.5f}")
    for name, subset, field in [
        ("area-comparisons.csv", "D7_and_D8", "threshold"),
        ("mature-transfer-scores.csv", "N2U_and_JSH_region", "threshold")
    ]:
        for r in read(name):
            if r["target"] != subset:
                continue
            horizon = r.get("baseline") or r["horizon"]
            t = int(r[field])
            y = labels[t] if subset == "D7_and_D8" else [
                min(int(external[k]["N2U_region"]), int(external[k]["JSH_L4_region"])) >= t for k in pairs]
            first, second = r["first"], r["second"]
            a, b = [average_precision(y, [float(area[k][f"p_{horizon}_{v}_{t}"]) for k in pairs]) for v in (first,second)]
            close(a, float(r["first_AP"]))
            close(b, float(r["second_AP"]))
            close(b-a, float(r["delta_AP"]))
            if horizon == "early" and t == 1 and first == "base" and second == "mean_area":
                print(f"{subset}   early mean area AP {b:.5f}, gain {b-a:+.5f}")
    for file, condition, col in [
        ("refit-draws.csv", lambda r: r["baseline"] == "early", "delta_AP"),
        ("area-refit.csv", lambda r: r["target"] == "D7_and_D8", "area_over_base")
    ]:
        selected = [r for r in read(file) if r["threshold"]=="1" and int(r["replicate"])>=0 and condition(r)]
        assert len(selected) == len({r["replicate"] for r in selected}) == 500
        v = [float(r[col]) for r in selected]
        print(f"{file}   central 95% of refitted gains {percentile(v, .025):+.5f} to {percentile(v, .975):+.5f}")
    print("Published scores agree with these pair-level recalculations.")


if __name__ == "__main__":
    check()
