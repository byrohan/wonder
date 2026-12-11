"""Cross-check raw-data extraction against the authors' separate publication tables."""
import argparse
from collections import Counter, defaultdict
import csv
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from sklearn.metrics import average_precision_score

from fetch import CACHE, ROOT, fetch
from uncertainty import WeightedAP


def read_contacts_excel():
    workbook = load_workbook(CACHE / "tables/contact_matrices.xlsx", read_only=True, data_only=True)
    values = {}
    for stage in range(1, 7):
        rows = iter(workbook[f"Dataset{stage}"].values)
        next(rows)
        types = next(rows)
        pres = next(rows)
        next(rows)
        current = None
        columns = {}
        for col, (name, kind) in enumerate(zip(pres[3:], types[3:]), start=3):
            current = kind or current
            if current in {"Sensory", "Motor", "Inter", "Modulatory"} and name:
                columns[col] = name
        cells = set(columns.values())
        table = {}
        for row in rows:
            post = row[2]
            if post in cells:
                for i, pre in columns.items():
                    if pre != post and row[i] is not None and row[i] > 0:
                        table[pre, post] = int(row[i])
        values[stage] = table
    workbook.close()
    return values


def read_synapse_table():
    sites = defaultdict(set)
    with (CACHE / "tables/synapse_list.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            sites[row["dataset"], row["pre"], row["post"]].add(row["syn_id"])
    return {key: len(v) for key, v in sites.items()}


def reference_ap(labels, scores):
    cumulative = positives = 0
    numerator = 0.0
    for _, tied in itertools.groupby(sorted(zip(scores, labels), reverse=True), key=lambda t: t[0]):
        group = list(tied)
        yes = sum(int(t[1]) for t in group)
        cumulative += len(group)
        positives += yes
        numerator += yes * positives / cumulative
    return numerator / positives


def verify(out):
    fetch(manifest_name="checks-sha256.json")
    contacts = read_contacts_excel()
    sites = read_synapse_table()
    frame = pd.read_csv(out / "pairs.csv.gz")
    cohort = {pair for pair in contacts[1] if sites.get(("Dataset1", *pair), 0) == 0}
    reported = set(zip(frame.pre, frame.post))
    assert reported == cohort, (len(cohort), sorted(cohort-reported)[:10], sorted(reported-cohort)[:10])
    for r in frame.itertuples():
        for d in range(1, 7):
            assert getattr(r, f"area{d}") == contacts[d].get((r.pre,r.post), 0)
            assert getattr(r, f"syn{d}") == sites.get((f"Dataset{d}",r.pre,r.post), 0)
            assert getattr(r, f"reverse{d}") == sites.get((f"Dataset{d}",r.post,r.pre), 0)
        for d in (7, 8):
            assert getattr(r, f"adult{d}") == sites.get((f"Dataset{d}",r.pre,r.post), 0)
        assert r.contact_count == sum((r.pre,r.post) in contacts[d] for d in range(2, 7))
        assert r.y1 == (min(r.adult7,r.adult8) >= 1)
        assert r.y2 == (min(r.adult7,r.adult8) >= 2)
    assert frame.groupby("group").fold.nunique().max() == 1
    max_error = 0.0
    for r in pd.read_csv(out / "summary.csv").itertuples():
        y = frame[f"y{r.adult_threshold}"].to_numpy()
        for method, value in [("base",r.base_AP), ("contact",r.contact_AP)]:
            scores = frame[f"p_{r.baseline}_{method}_{r.adult_threshold}"].to_numpy()
            error = abs(reference_ap(y, scores) - value)
            max_error = max(max_error, error)
            assert error < 2e-9, error
    # Check tied scores and zero-weight rows against a separate library implementation.
    rng = np.random.default_rng(1138)
    for _ in range(50):
        scores = rng.integers(0, 15, len(y))
        weights = rng.integers(0, 5, len(y))
        np.testing.assert_allclose(WeightedAP(y, scores)(weights), average_precision_score(y, scores, sample_weight=weights), atol=1e-12)
    result = dict(verified_pairs=len(frame), reconstructed_from="publication contact workbook and deduplicated synapse list",
                  fields_checked="all six larval contact areas, six forward and reverse chemical counts, two adult counts, contact frequency and binary outcomes",
                  independent_AP_max_absolute_error=max_error, grouped_outer_folds=True, tie_weight_checks=50)
    (out / "verification.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    verify(parser.parse_args().out)
