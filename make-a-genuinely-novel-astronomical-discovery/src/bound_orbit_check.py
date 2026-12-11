"""Is the Alcor companion on a bound orbit?  Two quantitative checks that need no radial velocity.

1. What bound orbits predict.  Draw random Keplerian orbits about the Alcor AB pair (semi-major axis
   log-uniform, eccentricity thermal or uniform, random phase and orientation), keep those seen at the
   observed projected separation, and compare their sky-plane relative speed with the measured one.
2. How often an unbound object would be there.  Count Gaia DR4 sources that share Alcor's parallax and
   proper motion (members of the Ursa Major group nucleus included) and scale their surface density to
   the 33 arcsec circle; also the fraction of the system's life an unbound object spends that close.
"""
import os, json
import numpy as np

HERE = os.path.dirname(__file__)
D = lambda *p: os.path.join(HERE, "..", *p)
M_TOT = 2.16                  # Alcor A (~1.8) + Alcor B (~0.3) + companion (0.06), Msun
SEP_AU = 807.3
AGE_YR = 414e6
K = 29.7847                   # km/s for a circular orbit of 1 au about 1 Msun


def kepler(M, e, n=60):
    E = M.copy()
    for _ in range(n):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def draw(n, ecc, rng):
    a = 10 ** rng.uniform(np.log10(100.0), np.log10(1e5), n)
    e = np.sqrt(rng.uniform(0, 1, n)) if ecc == "thermal" else rng.uniform(0, 0.95, n)
    E = kepler(rng.uniform(0, 2 * np.pi, n), e)
    x, y = a * (np.cos(E) - e), a * np.sqrt(1 - e ** 2) * np.sin(E)
    f = K * np.sqrt(M_TOT / a) / (1 - e * np.cos(E))
    vx, vy = -f * np.sin(E), f * np.sqrt(1 - e ** 2) * np.cos(E)
    # isotropic orientation: random unit vectors for the line of sight expressed in the orbital frame
    cosi = rng.uniform(-1, 1, n); sini = np.sqrt(1 - cosi ** 2); w = rng.uniform(0, 2 * np.pi, n)
    los = np.vstack([sini * np.cos(w), sini * np.sin(w), cosi])          # line of sight in orbital-frame coordinates
    r = np.vstack([x, y, np.zeros(n)]); v = np.vstack([vx, vy, np.zeros(n)])
    r_los = (r * los).sum(0); v_los = (v * los).sum(0)
    s = np.sqrt(np.clip((r ** 2).sum(0) - r_los ** 2, 0, None)); vt = np.sqrt(np.clip((v ** 2).sum(0) - v_los ** 2, 0, None))
    return a, s, vt, np.abs(v_los)


def main():
    rng = np.random.default_rng(11)
    char = json.load(open(D("out", "alcor_c_characterisation.json")))
    obs = {k: v["v_tan_rel_kms"] for k, v in char["relative_motion"].items() if "5.5 yr" not in k}     # long-baseline proper motions of Alcor only
    lo, hi = min(obs.values()), max(obs.values())
    out = dict(total_mass_msun=M_TOT, projected_separation_au=SEP_AU, observed_relative_tangential_speed_kms=obs,
               escape_speed_at_projected_sep_kms=float(K * np.sqrt(2 * M_TOT / SEP_AU)), circular_speed_at_projected_sep_kms=float(K * np.sqrt(M_TOT / SEP_AU)),
               bound_orbit_prediction={})
    for ecc in ("thermal", "uniform"):
        a, s, vt, vr = draw(4_000_000, ecc, rng)
        m = np.abs(s / SEP_AU - 1) < 0.03
        q = np.percentile(vt[m], [5, 16, 50, 84, 95])
        out["bound_orbit_prediction"][ecc] = dict(
            n_orbits_at_this_separation=int(m.sum()), tangential_speed_percentiles_kms=dict(zip(["p5", "p16", "p50", "p84", "p95"], map(float, q))),
            percentile_of_observed_low=float((vt[m] < lo).mean() * 100), percentile_of_observed_high=float((vt[m] < hi).mean() * 100),
            radial_speed_abs_percentiles_kms=dict(zip(["p50", "p84", "p95", "p99"], map(float, np.percentile(vr[m], [50, 84, 95, 99])))),
            semi_major_axis_au_percentiles=dict(zip(["p16", "p50", "p84"], map(float, np.percentile(a[m], [16, 50, 84])))),
            period_yr_median=float(np.median(np.sqrt(a[m] ** 3 / M_TOT))))
    # ---- unbound alternative ------------------------------------------------------------------------------
    ca = char["chance_alignment"]
    out["unbound_alternative"] = dict(
        comoving_gaia_sources_within_10deg=ca["n_comoving_within_10deg"], selection="parallax 38.0-43.5 mas, proper motion within 20 mas/yr (2.3 km/s) of Alcor's",
        expected_unbound_comovers_within_33arcsec=ca["expected_chance_within_sep"],
        crossing_time_yr_at_1kms=float(2 * SEP_AU * 1.496e8 / 1.0 / 3.156e7),
        fraction_of_system_age_spent_this_close_by_a_passing_object=float(2 * SEP_AU * 1.496e8 / 1.0 / 3.156e7 / AGE_YR))
    out["max_radial_velocity_difference_for_a_bound_orbit_kms"] = dict(
        if_v_tan_is_low=float(np.sqrt(max(out["escape_speed_at_projected_sep_kms"] ** 2 - lo ** 2, 0))),
        if_v_tan_is_high=float(np.sqrt(max(out["escape_speed_at_projected_sep_kms"] ** 2 - hi ** 2, 0))))
    json.dump(out, open(D("out", "alcor_c_bound_orbit_check.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
