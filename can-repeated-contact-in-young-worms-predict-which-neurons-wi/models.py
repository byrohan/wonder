"""Nested regularized classification with homolog-family-pair grouping."""
import numpy as np
from sklearn.compose import ColumnTransformer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

CAT = ["pre_class", "post_class", "type_pair"]
EARLY = ["birth_log_area", "birth_log_out", "birth_log_in", "log_reverse1", "log_syn2", "log_reverse2"]
LATER = ["freq_syn3_6", "log_syn3_6", "freq_reverse3_6", "log_reverse3_6"]
PENALTIES = (0.01, 0.1, 1.0, 10.0)
SEED = 20261210


def split_rows(frame, n, seed):
    strata = frame.y1.to_numpy() + frame.y2.to_numpy()
    splitter = StratifiedGroupKFold(n_splits=n, shuffle=True, random_state=seed)
    splits = list(splitter.split(np.zeros(len(frame)), strata, frame.group))
    for train, test in splits:
        assert set(frame.group.iloc[train]).isdisjoint(frame.group.iloc[test])
    return splits


def encoder(numeric, categorical):
    parts = [("scale", StandardScaler(), numeric)]
    if categorical:
        parts.append(("category", OneHotEncoder(handle_unknown="ignore"), categorical))
    return ColumnTransformer(parts, sparse_threshold=1.0)


def learner(c):
    return LogisticRegression(C=c, solver="liblinear", max_iter=1000, random_state=17)


def encode_folds(frame, numeric, categorical, splits):
    """Transform separately inside every fold; reuse only across penalty choices."""
    encoded = []
    for train, test in splits:
        enc = encoder(numeric, categorical)
        x = enc.fit_transform(frame.iloc[train])
        z = enc.transform(frame.iloc[test])
        encoded.append((train, test, x, z))
    return encoded


def nested_scores(frame, y, numeric, outer, seed=SEED, categorical=CAT):
    y = np.asarray(y, dtype=int)
    pred = np.full(len(frame), np.nan)
    tuning = []
    for k, (train, test) in enumerate(outer):
        train_frame = frame.iloc[train]
        inner = split_rows(train_frame, 4, seed + 101 + k)
        data = encode_folds(train_frame, numeric, categorical, inner)
        choices = []
        for c in PENALTIES:
            scores = []
            for ti, vi, x, z in data:
                model = learner(c).fit(x, y[train[ti]])
                scores.append(average_precision_score(y[train[vi]], model.predict_proba(z)[:, 1]))
            choices.append(np.mean(scores))
        c = PENALTIES[int(np.argmax(choices))]
        fit = make_pipeline(encoder(numeric, categorical), learner(c))
        fit.fit(train_frame, y[train])
        pred[test] = fit.predict_proba(frame.iloc[test])[:, 1]
        tuning.append({"outer_fold": k, "C": c, "mean_inner_AP": float(max(choices))})
    assert np.isfinite(pred).all() and ((pred >= 0) & (pred <= 1)).all()
    return pred, tuning
