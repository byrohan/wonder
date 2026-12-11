"""Systematic version of the Alcor result: ultracool companions of bright stars in Gaia DR4.

1. data/bright_g7.csv: every DR4 source with G < 7 (made with gaia_tap.scan_partitioned).
2. For bright stars within 125 pc, pull the candidate pairs that Gaia DR4's `gbms_multiples`
   table lists with a chance-alignment ratio below 0.1.
3. Keep companions with M_G > 14 (about M7 and later), then ask for each one:
   did it have a DR3 parallax? is it in SIMBAD? is it in the UltracoolSheet?
Output: out/bright_star_ucd_companions.csv
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(__file__); sys.path.insert(0, HERE)
from gaia_tap import sync
from new_in_dr4 import by_id
from simbad_match import simbad_cone_match

D = lambda *p: os.path.join(HERE, "..", *p)


def main():
    if not os.path.exists(D("data", "bright_g7.csv")):        # ~9 minutes: the archive has no usable index on G for anonymous queries
        from gaia_tap import scan_partitioned
        scan_partitioned("source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, radial_velocity",
                         "gaiadr4.gaia_source", "phot_g_mean_mag < 7.0", level=2, workers=6, progress=False).to_csv(D("data", "bright_g7.csv"), index=False)
    b = pd.read_csv(D("data", "bright_g7.csv")); b = b[b.parallax > 8].copy()
    print(len(b), "bright stars (G < 7) within 125 pc")
    pairs = by_id(b.source_id.tolist(), "SELECT source_id1, source_id2, r_ratio, multiplicity, group_id FROM gaiadr4.gbms_multiples WHERE r_ratio < 0.1 AND source_id2 IN ({ids})", chunk=300)
    print(len(pairs), "candidate pairs with a bright primary")
    pairs.to_csv(D("data", "bright_pairs.csv"), index=False)
    cols = ("source_id, ra, dec, parallax, parallax_error, pmra, pmdec, ruwe, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, "
            "visibility_periods_used, astrometric_params, unreliable_astrometry, astrometry_origin")
    c = by_id(sorted(pairs.source_id1.unique().tolist()), "SELECT " + cols + " FROM gaiadr4.gaia_source WHERE source_id IN ({ids})")
    d = pairs.merge(c, left_on="source_id1", right_on="source_id").merge(
        b.rename(columns=lambda x: x + "_pri"), left_on="source_id2", right_on="source_id_pri")
    d["M_G"] = d.phot_g_mean_mag + 5 * np.log10(d.parallax / 100.0)
    cosd = np.cos(np.deg2rad(d.dec_pri))
    d["sep_arcsec"] = np.hypot((d.ra - d.ra_pri) * cosd, d.dec - d.dec_pri) * 3600
    d["sep_au"] = d.sep_arcsec * 1000 / d.parallax_pri
    d["dplx_sigma"] = (d.parallax - d.parallax_pri) / np.hypot(d.parallax_error, d.parallax_error_pri)
    d["dpm"] = np.hypot(d.pmra - d.pmra_pri, d.pmdec - d.pmdec_pri)
    u = d[(d.M_G > 14)].copy()
    print(len(u), "pairs whose companion has M_G > 14;", u.source_id1.nunique(), "distinct companions")
    # DR3 status
    nb = by_id(sorted(u.source_id1.unique().tolist()), "SELECT source_id, dr3_source_id FROM gaiadr4.dr3_neighbourhood WHERE source_id IN ({ids})")
    dr3 = by_id(sorted(nb.dr3_source_id.unique().tolist()), "SELECT source_id AS dr3_source_id, parallax AS dr3_parallax FROM gaiadr3.gaia_source WHERE source_id IN ({ids})") if len(nb) else pd.DataFrame(columns=["dr3_source_id", "dr3_parallax"])
    best = nb.merge(dr3, on="dr3_source_id", how="left").groupby("source_id").agg(n_dr3=("dr3_source_id", "size"), dr3_parallax=("dr3_parallax", "max")).reset_index()
    u = u.merge(best, left_on="source_id1", right_on="source_id", how="left", suffixes=("", "_nb"))
    u["new_parallax_in_dr4"] = u.dr3_parallax.isna()
    # literature: SIMBAD cone (8 arcsec at J2000) and UltracoolSheet (10 arcsec at J2000)
    dt = 2000.0 - 2017.5
    u["ra2000"] = u.ra + u.pmra * dt / 3.6e6 / np.cos(np.deg2rad(u.dec)); u["dec2000"] = u.dec + u.pmdec * dt / 3.6e6
    uniq = u.drop_duplicates("source_id1")
    try:
        m = simbad_cone_match(uniq, "ra2000", "dec2000", radius_arcsec=8, key="source_id1")
        m["source_id1"] = m.source_id1.astype("int64")
        first = m.sort_values("sep_arcsec").groupby("source_id1").first().reset_index()[["source_id1", "main_id", "otype", "sp_type", "sep_arcsec"]]
        u = u.merge(first.rename(columns={"sep_arcsec": "simbad_sep"}), on="source_id1", how="left")
        # name and spectral type of each primary (brightest SIMBAD object within 5 arcsec of its J2000 position)
        pr = u.drop_duplicates("source_id2")[["source_id2", "ra_pri", "dec_pri", "pmra_pri", "pmdec_pri"]].copy()
        pr["ra0"] = pr.ra_pri + pr.pmra_pri * dt / 3.6e6 / np.cos(np.deg2rad(pr.dec_pri)); pr["dec0"] = pr.dec_pri + pr.pmdec_pri * dt / 3.6e6
        mp = simbad_cone_match(pr, "ra0", "dec0", radius_arcsec=5, key="source_id2"); mp["source_id2"] = mp.source_id2.astype("int64")
        mp = mp.sort_values("sep_arcsec").groupby("source_id2").first().reset_index()[["source_id2", "main_id", "sp_type"]]
        u = u.merge(mp.rename(columns={"main_id": "primary_name", "sp_type": "primary_sptype"}), on="source_id2", how="left")
    except Exception as e:
        print("SIMBAD failed:", str(e)[:200]); u["main_id"] = np.nan
    try:
        s = pd.read_csv(D("data", "ref", "ucs", "ucs_Main.csv"), low_memory=False)
        sr, sd = pd.to_numeric(s.ra_j2000_formula, errors="coerce").values, pd.to_numeric(s.dec_j2000_formula, errors="coerce").values
        names = []
        for r, dd in zip(u.ra2000, u.dec2000):
            sep = np.hypot((sr - r) * np.cos(np.deg2rad(dd)), sd - dd) * 3600; i = np.nanargmin(sep)
            names.append(s.name.iloc[i] if sep[i] < 10 else np.nan)
        u["ultracoolsheet"] = names
    except Exception as e:
        print("UCS failed:", str(e)[:200]); u["ultracoolsheet"] = np.nan
    u["unreported"] = u.main_id.isna() & u.ultracoolsheet.isna()
    keep = ["source_id1", "source_id2", "r_ratio", "multiplicity", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "ruwe", "phot_g_mean_mag",
            "phot_rp_mean_mag", "M_G", "visibility_periods_used", "unreliable_astrometry", "astrometry_origin", "phot_g_mean_mag_pri", "parallax_pri", "pmra_pri", "pmdec_pri",
            "ra_pri", "dec_pri", "sep_arcsec", "sep_au", "dplx_sigma", "dpm", "new_parallax_in_dr4", "primary_name", "primary_sptype", "main_id", "otype", "sp_type", "ultracoolsheet", "unreported"]
    u = u[keep].sort_values(["unreported", "M_G"], ascending=[False, False])
    os.makedirs(D("out"), exist_ok=True); u.to_csv(D("out", "bright_star_ucd_companions.csv"), index=False)
    print("unreported:", int(u.unreported.sum()), "| of which new parallax in DR4:", int((u.unreported & u.new_parallax_in_dr4).sum()))
    pd.set_option("display.width", 260, "display.max_columns", 40, "display.max_rows", 200)
    show = ["source_id1", "primary_name", "primary_sptype", "phot_g_mean_mag_pri", "sep_arcsec", "sep_au", "r_ratio", "parallax", "parallax_pri", "dplx_sigma", "dpm", "phot_g_mean_mag", "M_G", "new_parallax_in_dr4"]
    print(u[u.unreported][show].to_string())
    print("--- L-type range (M_G > 16.5), all:")
    print(u[u.M_G > 16.5][["source_id1", "primary_name", "phot_g_mean_mag_pri", "sep_arcsec", "M_G", "main_id", "sp_type", "ultracoolsheet", "unreported"]].to_string())


if __name__ == "__main__":
    main()
