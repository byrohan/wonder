"""Physical characterisation of the Alcor companion candidate (Gaia DR4 1565090038328509696).

1. Spectral type from absolute magnitudes and colours, calibrated on the UltracoolSheet
   (Best et al., public Google sheet; data/ref/ucs/ucs_Main.csv).
2. Mass from BHAC15 evolutionary models (Baraffe et al. 2015) at the age of the Ursa Major group.
3. Relative motion with respect to Alcor and comparison with the escape velocity.
4. Chance-alignment estimate from the Gaia DR4 field density of co-moving stars.
Writes out/alcor_c_characterisation.json and figures/alcor_c_cmd.png, figures/alcor_c_mass.png.
"""
import os, re, json, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(__file__)
sys.path.insert(0, HERE)
D = lambda *p: os.path.join(HERE, "..", *p)

# ---- measurements -----------------------------------------------------------------------
PLX, PLX_E = 40.664, 0.168                       # Gaia DR4 (mas); own epoch fit gives 40.61 +/- 0.18
G, RP, BP = 19.105, 17.360, 20.394               # Gaia DR4
J, H, JH_E = 13.94, 13.20, 0.15                  # this work, 2MASS Atlas images (see twomass_alcor_c.py)
KS, KS_E = 12.79, 0.10                           # this work, mirror subtraction of Alcor's spike (twomass_mirror_photometry.py); same method gives H = 13.28
TEFF, TEFF_E = 2011.0, 87.0                      # Gaia DR4 ap_xp.teff_espucd
PM = (114.554, -11.606)                          # Gaia DR4 (mas/yr)
SEP_ARCSEC = 32.83
AGE, AGE_E = 0.414, 0.023                        # UMa group, Jones et al. 2015 (Gyr)
ALCOR_PM = {"Tycho-2 (century baseline)": (119.0, -18.3), "Hipparcos 2007 (1991.25)": (120.21, -16.04),
            "Hipparcos->Gaia DR4 positions (26 yr)": (117.2, -22.9), "Gaia DR4 (2017.5, 5.5 yr)": (112.61, -31.19)}
M_SYSTEM = 2.1                                   # Alcor A (~1.8 Msun) + Alcor B (~0.3 Msun)

DM = 5 * np.log10(1000.0 / PLX) - 5
dist = 1000.0 / PLX
ABS = dict(M_G=G - DM, M_RP=RP - DM, M_J=J - DM, M_H=H - DM, M_Ks=KS - DM)
COL = dict(G_RP=G - RP, G_J=G - J, J_H=J - H, J_Ks=J - KS)


def ucs_sequence():
    d = pd.read_csv(D("data", "ref", "ucs", "ucs_Main.csv"), low_memory=False)
    num = lambda c: pd.to_numeric(d[c], errors="coerce")
    t = pd.DataFrame(dict(name=d["name"], ra=num("ra_j2000_formula"), dec=num("dec_j2000_formula"), spt=num("sptnum_formula"),
                          plx=num("plx_formula"), eplx=num("plxerr_formula"), G=num("G_Gaia"), RP=num("RP_Gaia"),
                          J=num("J_2MASS"), H=num("H_2MASS"), K=num("Ks_2MASS"), unres=d["multiplesystem_unresolved_in_this_table"].astype(str),
                          age=d["age_category"].astype(str)))
    near = t[np.hypot((t.ra - 201.3079) * np.cos(np.deg2rad(55.0)), t.dec - 54.9969) < 0.1]
    ok = (t.plx / t.eplx > 10) & (t.plx > 5) & ~t.unres.str.upper().str.startswith("Y")
    t = t[ok].copy(); dm = 5 * np.log10(1000 / t.plx) - 5
    t["M_G"], t["M_J"], t["M_H"], t["M_Ks"] = t.G - dm, t.J - dm, t.H - dm, t.K - dm
    t["G_RP"], t["G_J"], t["J_H"], t["J_Ks"] = t.G - t.RP, t.G - t.J, t.J - t.H, t.J - t.K
    return t, near, len(d)


def spt_from(t, key, value):
    """Spectral type at which the median relation key(spt) equals value (UCS numeric type: M6=6, L0=10)."""
    g = t.dropna(subset=[key, "spt"]); g = g[(g.spt >= 6) & (g.spt <= 18)]
    b = g.groupby(np.floor(g.spt))[key].agg(["median", "count", "std"]); b = b[b["count"] >= 5]
    x, y = b.index.values + 0.25, b["median"].values
    if not np.all(np.diff(y) > 0):                      # enforce monotonicity for the inversion
        y = np.maximum.accumulate(y)
    return float(np.interp(value, y, x)), b


def read_bhac(path, ncol_tail):
    """Parse a BHAC15 isochrone file -> {age_gyr: array(mass, teff, logL, logg, R, tail columns...)}."""
    iso, age = {}, None
    for line in open(path):
        m = re.match(r"!\s+t \(Gyr\) =\s+([\d.]+)", line)
        if m: age = float(m.group(1)); iso[age] = []; continue
        if age is None or line.lstrip().startswith("!") or not line.strip(): continue
        v = line.split()
        try: v = [float(x) for x in v]
        except ValueError: continue
        iso[age].append(v[:5] + v[-ncol_tail:])
    return {a: np.array(r) for a, r in iso.items() if len(r)}


def model_mass(iso, col, value, age):
    """Mass at which model quantity `col` equals `value` at `age` (linear in log age between isochrones)."""
    ages = np.array(sorted(iso)); i = np.clip(np.searchsorted(ages, age) - 1, 0, len(ages) - 2)
    a0, a1 = ages[i], ages[i + 1]; f = (np.log10(age) - np.log10(a0)) / (np.log10(a1) - np.log10(a0))
    grid = np.intersect1d(iso[a0][:, 0], iso[a1][:, 0]); grid = grid[grid <= 0.2]
    q = lambda a: np.array([iso[a][iso[a][:, 0] == m][0, col] for m in grid])
    y = (1 - f) * q(a0) + f * q(a1)
    order = np.argsort(y)
    return float(np.interp(value, y[order], grid[order]))


def main():
    out = dict(distance_pc=dist, distance_modulus=DM, absolute_mags=ABS, colours=COL,
               projected_separation_au=SEP_ARCSEC * dist)
    # ---------------- spectral type --------------------------------------------------------
    t, near, n_ucs = ucs_sequence()
    out["ultracoolsheet"] = dict(n_rows=n_ucs, entries_within_6arcmin=near[["name", "ra", "dec", "spt"]].to_dict("records"))
    spt = {}
    for key, val in (("M_G", ABS["M_G"]), ("M_J", ABS["M_J"]), ("M_H", ABS["M_H"]), ("M_Ks", ABS["M_Ks"]), ("G_RP", COL["G_RP"]), ("G_J", COL["G_J"])):
        spt[key], _ = spt_from(t, key, val)
    out["spt_numeric_by_indicator"] = spt
    # near-infrared colour and Ks absolute magnitude of field dwarfs by type, for comparison with the 2MASS Ks detections
    g = t[(t.spt >= 8) & (t.spt < 15)].dropna(subset=["J_Ks", "M_Ks"])
    out["field_sequence_by_type"] = {("M%d" % k if k < 10 else "L%d" % (k - 10)): dict(n=int(len(v)), J_Ks_median=float(v.J_Ks.median()), J_Ks_std=float(v.J_Ks.std()),
                                                                                         M_Ks_median=float(v.M_Ks.median()), M_Ks_std=float(v.M_Ks.std()))
                                     for k, v in g.groupby(np.floor(g.spt).astype(int))}
    vals = np.array([spt[k] for k in ("M_G", "M_J", "M_H")]); out["spt_adopted_numeric"] = float(np.mean(vals))
    name = lambda s: ("M%.1f" % s) if s < 10 else ("L%.1f" % (s - 10)); out["spt_adopted"] = name(np.mean(vals))
    out["spt_range"] = (name(min(spt.values())), name(max(spt.values())))
    # ---------------- mass -----------------------------------------------------------------
    gaia = read_bhac(D("data", "ref", "bhac15", "BHAC15_iso.GAIA.txt"), 3)     # tail: G, BP, RP
    tm = read_bhac(D("data", "ref", "bhac15", "BHAC15_iso.2mass.txt"), 3)      # tail: J, H, Ks
    rng = np.random.default_rng(3); n = 4000
    ages = np.clip(rng.normal(AGE, AGE_E, n), 0.25, 0.9)
    draws = dict(Teff=(tm, 1, rng.normal(TEFF, TEFF_E, n)), M_J=(tm, 5, rng.normal(ABS["M_J"], JH_E, n)),
                 M_H=(tm, 6, rng.normal(ABS["M_H"], JH_E, n)), M_G=(gaia, 5, rng.normal(ABS["M_G"], 0.05, n)),
                 M_Ks=(tm, 7, rng.normal(ABS["M_Ks"], KS_E, n)))
    mass = {}
    for k, (iso, col, v) in draws.items():
        m = np.array([model_mass(iso, col, vi, ai) for vi, ai in zip(v, ages)])
        mass[k] = dict(median_msun=float(np.median(m)), p16=float(np.percentile(m, 16)), p84=float(np.percentile(m, 84)),
                       median_mjup=float(np.median(m) * 1047.57))
        mass[k]["wide_age_range_msun"] = [model_mass(iso, col, float(np.median(v)), a) for a in (0.3, 0.4, 0.5, 0.625)]
    out["mass_bhac15"] = mass
    out["mass_adopted_msun"] = float(np.mean([mass[k]["median_msun"] for k in ("Teff", "M_J", "M_H")]))
    out["mass_adopted_mjup"] = out["mass_adopted_msun"] * 1047.57
    out["hydrogen_burning_limit_msun"] = 0.072
    # ---------------- relative motion ------------------------------------------------------
    k = 4.74047 * dist / 1000.0
    rel = {}
    for label, (a, b) in ALCOR_PM.items():
        dmu = np.hypot(PM[0] - a, PM[1] - b); rel[label] = dict(dpm_mas_yr=float(dmu), v_tan_rel_kms=float(k * dmu))
    out["relative_motion"] = rel
    out["v_escape_kms_at_projected_sep"] = float(42.12 * np.sqrt(M_SYSTEM / out["projected_separation_au"]))
    out["v_circular_kms_at_projected_sep"] = float(29.78 * np.sqrt(M_SYSTEM / out["projected_separation_au"]))
    out["orbital_period_yr_if_a_equals_sep"] = float(np.sqrt(out["projected_separation_au"] ** 3 / M_SYSTEM))
    # ---------------- chance alignment -----------------------------------------------------
    try:
        from gaia_tap import sync
        R = 10.0
        q = (f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',201.3074,54.9878,{R})) "
             f"AND parallax BETWEEN 38.0 AND 43.5 AND parallax_over_error > 10 AND unreliable_astrometry='false' "
             f"AND SQRT(POWER(pmra-117.0,2)+POWER(pmdec+20.0,2)) < 20")
        ncm = int(sync(q, timeout=120).n.iloc[0])
        area_ratio = (SEP_ARCSEC / 3600.0 / R) ** 2
        out["chance_alignment"] = dict(n_comoving_within_10deg=ncm, includes="Alcor, Mizar A/B and the candidate themselves",
                                       expected_chance_within_sep=float((ncm - 1) * area_ratio))
    except Exception as e:
        out["chance_alignment"] = dict(error=str(e)[-200:])
    os.makedirs(D("out"), exist_ok=True); json.dump(out, open(D("out", "alcor_c_characterisation.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
    # ---------------- figures --------------------------------------------------------------
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
    s = t.dropna(subset=["M_G", "G_RP", "spt"]); s = s[(s.spt >= 6) & (s.spt <= 19)]
    sc = ax[0].scatter(s.G_RP, s.M_G, c=s.spt, cmap="viridis", s=9, vmin=6, vmax=19)
    ax[0].errorbar([COL["G_RP"]], [ABS["M_G"]], xerr=[0.03], yerr=[0.02], fmt="*", color="tab:red", ms=16, mec="k", label="Alcor companion")
    ax[0].invert_yaxis(); ax[0].set_xlim(1.2, 2.1); ax[0].set_ylim(21, 12.5); ax[0].set_xlabel("G - RP"); ax[0].set_ylabel("M_G"); ax[0].legend()
    cb = fig.colorbar(sc, ax=ax[0]); cb.set_ticks([6, 8, 10, 12, 14, 16, 18]); cb.set_ticklabels(["M6", "M8", "L0", "L2", "L4", "L6", "L8"])
    s = t.dropna(subset=["M_J", "spt"]); s = s[(s.spt >= 6) & (s.spt <= 19)]
    ax[1].scatter(s.spt, s.M_J, s=7, color="0.6", label="UltracoolSheet (parallax S/N > 10)")
    ax[1].axhspan(ABS["M_J"] - JH_E, ABS["M_J"] + JH_E, color="tab:red", alpha=0.3, label="Alcor companion, M_J (this work)")
    ax[1].set_xticks([6, 8, 10, 12, 14, 16, 18]); ax[1].set_xticklabels(["M6", "M8", "L0", "L2", "L4", "L6", "L8"])
    ax[1].invert_yaxis(); ax[1].set_ylim(15.5, 9.5); ax[1].set_xlabel("spectral type"); ax[1].set_ylabel("M_J (2MASS)"); ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(D("figures", "alcor_c_cmd.png"), dpi=130)
    fig, ax = plt.subplots(figsize=(6.2, 4.6))
    aa = np.array([0.2, 0.3, 0.4, 0.5, 0.625, 0.8, 1.0, 2.0, 5.0])
    for m in (0.04, 0.05, 0.06, 0.07, 0.072, 0.075, 0.08, 0.09):
        pts = [(a, tm[a][tm[a][:, 0] == m][0, 1]) for a in aa if (tm[a][:, 0] == m).any()]
        ax.plot(*zip(*pts), label=f"{m:g}", lw=1.3)
    ax.errorbar([AGE], [TEFF], xerr=[AGE_E], yerr=[TEFF_E], fmt="*", ms=15, color="tab:red", mec="k", zorder=5)
    ax.set_xscale("log"); ax.set_xlabel("age (Gyr)"); ax.set_ylabel("Teff (K)"); ax.set_ylim(1300, 2900)
    ax.legend(title="BHAC15 mass (Msun)", fontsize=7, ncol=2); ax.set_title("Alcor companion vs. BHAC15 cooling tracks", fontsize=10)
    fig.tight_layout(); fig.savefig(D("figures", "alcor_c_mass.png"), dpi=130)


if __name__ == "__main__":
    main()
