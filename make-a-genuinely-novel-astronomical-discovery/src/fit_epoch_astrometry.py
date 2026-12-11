"""Independent 5-parameter astrometric fit to the Gaia DR4 epoch astrometry of one source.

Input: DataLink EPOCH_ASTROMETRY product (ECSV, DATAMODEL_STANDARD) saved by hand in data/alcor/gaia/.
Model for each along-scan CCD abscissa w (mas, relative to the reference point ra0/dec0 in the file header):
    w = (da + pma*tau) * sin(theta) + (dd + pmd*tau) * cos(theta) + plx * f_AL
with theta the scan position angle and tau the barycentric time in years since J2017.5.
"""
import sys, os, json
import numpy as np
from astropy.table import Table

J2017P5_NS = 7.5 * 365.25 * 86400e9          # J2017.5 expressed in ns since J2010.0 (TCB)


def load(path):
    t = Table.read(path, format="ascii.ecsv")
    rows = []
    for r in t:
        n = len(r["centroid_pos_al"])
        for i in range(n):
            rows.append((r["transit_id"], (r["obs_time_tcb"][i] + r["obs_time_bary_corr"] - J2017P5_NS) / (365.25 * 86400e9),
                         np.deg2rad(r["scan_pos_angle"][i]), r["parallax_factor_al"], r["centroid_pos_al"][i],
                         r["centroid_pos_error_al"][i], bool(r["used_by_agis_al"][i]), bool(r["blended"]), bool(r["multipeak"])))
    a = np.array(rows, dtype=[("tid", "i8"), ("tau", "f8"), ("th", "f8"), ("fal", "f8"), ("w", "f8"), ("e", "f8"),
                              ("used", "?"), ("blend", "?"), ("multi", "?")])
    return a, t.meta


def design(a, with_plx=True):
    s, c = np.sin(a["th"]), np.cos(a["th"])
    cols = [s, c, s * a["tau"], c * a["tau"]] + ([a["fal"]] if with_plx else [])
    return np.vstack(cols).T


def fit(a, jitter=0.0, with_plx=True):
    A = design(a, with_plx); sig = np.hypot(a["e"], jitter)
    Aw, yw = A / sig[:, None], a["w"] / sig
    cov = np.linalg.inv(Aw.T @ Aw); p = cov @ Aw.T @ yw
    res = a["w"] - A @ p
    return p, np.sqrt(np.diag(cov)), res, float(np.sum((res / sig) ** 2)), len(a) - A.shape[1]


def solve(a):
    """Fit with an added jitter term chosen so that reduced chi2 = 1, and 4-sigma clipping."""
    keep = np.ones(len(a), bool)
    for _ in range(4):
        lo, hi = 0.0, 5.0
        for _ in range(40):
            mid = 0.5 * (lo + hi); _, _, _, chi2, dof = fit(a[keep], mid)
            lo, hi = (mid, hi) if chi2 / dof > 1 else (lo, mid)
        jit = 0.5 * (lo + hi)
        p, e, res, chi2, dof = fit(a[keep], jit)
        allres = a["w"] - design(a) @ p
        new = np.abs(allres) < 4 * np.hypot(a["e"], jit)
        if (new == keep).all(): break
        keep = new
    return p, e, jit, keep


def main(path):
    a, meta = load(path)
    a = a[np.isfinite(a["w"]) & np.isfinite(a["e"])]
    used = a[a["used"]]
    out = dict(source_id=str(meta.get("source_id")), ra0=float(meta["ra0"]), dec0=float(meta["dec0"]), time_frame=str(meta.get("Time Frame")),
               n_ccd_obs=int(len(a)), n_used_by_agis=int(len(used)), n_transits=int(len(np.unique(a["tid"]))),
               time_span_yr=(float(a["tau"].min() + 2017.5), float(a["tau"].max() + 2017.5)))
    names = ["d_ra_cosdec_mas", "d_dec_mas", "pmra", "pmdec", "parallax"]
    p, e, jit, keep = solve(used)
    out["fit_all"] = dict({n: (float(v), float(s)) for n, v, s in zip(names, p, e)}, jitter_mas=float(jit), n=int(keep.sum()))
    # no-parallax model for comparison (how strongly do the data demand a parallax?)
    _, _, _, chi2_5, dof5 = fit(used[keep], jit)
    _, _, _, chi2_4, dof4 = fit(used[keep], jit, with_plx=False)
    out["delta_chi2_without_parallax"] = float(chi2_4 - chi2_5)
    # split by time and by scan direction: a real parallax must appear in every subset
    tm = np.median(used["tau"])
    for label, m in (("first_half", used["tau"] < tm), ("second_half", used["tau"] >= tm),
                     ("scan_angle_sin_pos", np.sin(used["th"]) >= 0), ("scan_angle_sin_neg", np.sin(used["th"]) < 0)):
        ps, es, js, ks = solve(used[m])
        out[label] = dict({n: (float(v), float(s)) for n, v, s in zip(names, ps, es)}, n=int(ks.sum()))
    # bootstrap over transits
    rng = np.random.default_rng(1); tids = np.unique(used["tid"]); boot = []
    for _ in range(400):
        pick = rng.choice(tids, len(tids)); sel = np.concatenate([np.flatnonzero(used["tid"] == t) for t in pick])
        boot.append(fit(used[sel], jit)[0])
    boot = np.array(boot); out["bootstrap_std"] = {n: float(s) for n, s in zip(names, boot.std(0))}
    ra = out["ra0"] + p[0] / 3.6e6 / np.cos(np.deg2rad(out["dec0"])); dec = out["dec0"] + p[1] / 3.6e6
    out["position_2017p5"] = (float(ra), float(dec))
    print(json.dumps(out, indent=1))
    return out, used[keep], p


if __name__ == "__main__":
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..", "data", "alcor", "gaia", "EPOCH_ASTROMETRY.bin")
    out, _, _ = main(path)
    json.dump(out, open(os.path.join(os.path.dirname(__file__), "..", "out", "alcor_c_epoch_astrometry_fit.json"), "w"), indent=1)
