"""Characterize coverage; construct larval predictors before attaching adult labels."""
from collections import Counter
import json
import runpy

import numpy as np
import pandas as pd

from fetch import CACHE, ROOT, sha256


def read_json(name):
    return json.loads((CACHE / name).read_bytes())


def metadata():
    module = "src/data/neuron_info.py"
    expected = json.loads((ROOT / "source-sha256.json").read_text())[module]
    if sha256(CACHE / module) != expected:
        raise ValueError("The neuron metadata file differs from the reviewed revision")
    rules = runpy.run_path(str(CACHE / module))
    info = {}
    for cls in rules["neuron_list"]:
        if not rules["in_brain"](cls) or not rules["is_neuron"](cls):
            continue
        for n in rules["class_members"](cls):
            info[n] = dict(cell_class=cls, kind=rules["ntype"](n), family=rules["npair"](n))
    return info


def membrane_contacts(stage):
    frame = pd.read_csv(CACHE / "data/physical_contact" / f"Dataset{stage}_adjacency.csv", index_col=0)
    assert frame.index.is_unique and frame.columns.is_unique
    assert set(frame.index) == set(frame.columns)
    frame = frame.reindex(index=frame.columns)
    arr = frame.to_numpy()
    assert np.isfinite(arr).all() and (arr >= 0).all()
    np.testing.assert_array_equal(arr, arr.T)
    return frame


def site_counts(stage):
    records = read_json(f"data/synapses/Dataset{stage}_synapses.json")
    keys = set()
    counts = Counter()
    duplicates = 0
    for site in records:
        key = site["catmaid_id"]
        if isinstance(key, list):
            assert len(key) == 1
            key = key[0]
        assert key not in keys
        keys.add(key)
        assert len(site["post"]) == len(site["post_tid"])
        partners = set(site["post"])
        duplicates += len(site["post"]) - len(partners)
        counts.update((site["pre"], p) for p in partners)
    audit = dict(sites=len(keys), repeated_partner_entries=duplicates, directed_site_partners=sum(counts.values()))
    return counts, audit


def adult_roster(stage):
    skeletons = read_json(f"data/skeletons/Dataset{stage}_skeletons.json")
    return {n for n, s in skeletons.items() if s["length"] > 0 and len(s["arbor"]) > 0}


def build_features(neurons, info, areas, larval):
    """Adult counts and adult geometry are deliberately unavailable here."""
    incoming, outgoing = Counter(), Counter()
    for (pre, post), sites in larval[1].items():
        if pre != post and pre in info and post in info:
            outgoing[pre] += sites
            incoming[post] += sites
    rows = []
    for pre in neurons:
        for post in neurons:
            birth = areas[1].at[pre, post]
            if pre == post or birth <= 0 or larval[1][pre, post]:
                continue
            pf, qf = info[pre]["family"], info[post]["family"]
            row = dict(
                pre=pre, post=post, family_pre=pf, family_post=qf,
                group="|".join(sorted((pf, qf))),
                pre_class=info[pre]["cell_class"], post_class=info[post]["cell_class"],
                type_pair=info[pre]["kind"] + ">" + info[post]["kind"],
                birth_log_area=np.log(birth), birth_log_out=np.log1p(outgoing[pre]),
                birth_log_in=np.log1p(incoming[post]),
            )
            for stage in range(1, 7):
                row[f"area{stage}"] = int(areas[stage].at[pre, post])
                row[f"syn{stage}"] = larval[stage][pre, post]
                row[f"reverse{stage}"] = larval[stage][post, pre]
            row["contact_count"] = sum(row[f"area{i}"] > 0 for i in range(2, 7))
            row["log_reverse1"] = np.log1p(row["reverse1"])
            for prefix in ("syn", "reverse"):
                row["log_" + prefix + "2"] = np.log1p(row[prefix + "2"])
                later = [row[prefix + str(i)] for i in range(3, 7)]
                row["freq_" + prefix + "3_6"] = sum(v > 0 for v in later)
                row["log_" + prefix + "3_6"] = np.log1p(sum(later))
            rows.append(row)
    return pd.DataFrame(rows)


def make_cohort():
    info = metadata()
    areas = {i: membrane_contacts(i) for i in range(1, 7)}
    shared = set(info).intersection(*(set(frame.columns) for frame in areas.values()))
    coverage = {}
    for stage in (7, 8):
        roster = adult_roster(stage)
        coverage[str(stage)] = sorted(shared - roster)
    neurons = sorted(shared - set(coverage["7"]) - set(coverage["8"]))
    stage_counts, counts_audit = {}, {}
    for stage in range(1, 7):
        stage_counts[stage], counts_audit[stage] = site_counts(stage)
    frame = build_features(neurons, info, areas, stage_counts)
    # Labels are a separate join. This is the first read of any adult synapse file.
    for stage in (7, 8):
        counts, counts_audit[stage] = site_counts(stage)
        frame[f"adult{stage}"] = [counts[a, b] for a, b in zip(frame.pre, frame.post)]
    for threshold in (1, 2):
        frame[f"y{threshold}"] = ((frame.adult7 >= threshold) & (frame.adult8 >= threshold)).astype(int)
    assert not frame.duplicated(["pre", "post"]).any()
    assert (frame.area1 > 0).all() and (frame.syn1 == 0).all()
    assert (frame.pre != frame.post).all() and (frame.y2 <= frame.y1).all()
    a = areas[1].loc[neurons, neurons].to_numpy()
    positive_offdiag = np.count_nonzero(a - np.diag(np.diag(a)))
    audit = dict(
        revision="Witvliet nature2021; see source-sha256.json",
        stage_contact_matrix_sizes={i: len(f) for i, f in areas.items()},
        in_brain_neurons_by_contact_matrix={i: len(set(info).intersection(f.columns)) for i, f in areas.items()},
        missing_birth_neurons_in_later_matrices={i: sorted((set(info) & set(areas[1].columns)) - set(f.columns)) for i, f in areas.items()},
        missing_from_adult_skeletons=coverage, shared_neurons=len(neurons), eligible_directed_pairs=len(frame),
        birth_contact_directions=int(positive_offdiag), excluded_existing_directions=int(positive_offdiag-len(frame)),
        bilateral_pair_groups=frame.group.nunique(), endpoint_blocks=len(set(frame.family_pre) | set(frame.family_post)),
        adult7_only=int(((frame.adult7 > 0) & (frame.adult8 == 0)).sum()),
        adult8_only=int(((frame.adult8 > 0) & (frame.adult7 == 0)).sum()),
        positive_both_one=int(frame.y1.sum()), positive_both_two=int(frame.y2.sum()),
        raw_synapse_records=counts_audit,
    )
    return frame, audit
