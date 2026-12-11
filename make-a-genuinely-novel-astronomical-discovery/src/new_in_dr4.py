"""Step 2 of the nearby-star search: which reliable DR4 sources within 25 pc had no parallax in DR3?

Input : data/nearby_dr4.csv from nearby_census.py (parallax > 40 mas, S/N > 8).
Output: data/nearby_new_in_dr4.csv (+ SIMBAD match) and out/new_in_dr4_candidates.csv (compact, committed).
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(__file__); sys.path.insert(0, HERE)
from gaia_tap import sync
from simbad_match import simbad_cone_match

D = lambda *p: os.path.join(HERE, "..", *p)


def by_id(ids, sql, chunk=400):
    parts = []
    for i in range(0, len(ids), chunk):
        sub = ",".join(str(x) for x in ids[i:i + chunk])
        for attempt in range(4):
            try:
                parts.append(sync(sql.format(ids=sub), timeout=180)); break
            except Exception as e:
                if attempt == 3: raise
    return pd.concat(parts, ignore_index=True)


def main():
    d = pd.read_csv(D("data", "nearby_dr4.csv"), low_memory=False)
    good = d[d.unreliable_astrometry.astype(str).str.lower() == "false"].copy()
    print(len(d), "census rows;", len(good), "with unreliable_astrometry = false")
    nb = by_id(good.source_id.tolist(), "SELECT source_id, dr3_source_id, angular_distance, probable_match FROM gaiadr4.dr3_neighbourhood WHERE source_id IN ({ids})")
    dr3 = by_id(sorted(nb.dr3_source_id.unique().tolist()), "SELECT source_id AS dr3_source_id, parallax AS dr3_parallax, astrometric_params_solved AS dr3_params, visibility_periods_used AS dr3_vis FROM gaiadr3.gaia_source WHERE source_id IN ({ids})")
    nb = nb.merge(dr3, on="dr3_source_id", how="left")
    best = nb.groupby("source_id").agg(n_dr3=("dr3_source_id", "size"), dr3_max_parallax=("dr3_parallax", "max")).reset_index()
    good = good.merge(best, on="source_id", how="left")
    new = good[good.dr3_max_parallax.isna()].copy()          # no DR3 neighbour at all, or none with a parallax
    print(len(new), "sources with a reliable DR4 parallax > 40 mas and no DR3 parallax")
    # SIMBAD cone match at the J2000 position (20 arcsec)
    dt = 2000.0 - 2017.5
    new["ra2000"] = new.ra + new.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.deg2rad(new.dec)); new["dec2000"] = new.dec + new.pmdec.fillna(0) * dt / 3.6e6
    try:
        m = simbad_cone_match(new, "ra2000", "dec2000", radius_arcsec=20)
        first = m.sort_values("sep_arcsec").groupby("source_id").first().reset_index()
        new = new.merge(first[["source_id", "main_id", "otype", "sp_type", "plx_value", "sep_arcsec"]], on="source_id", how="left")
    except Exception as e:
        print("SIMBAD match failed:", str(e)[:200])
    new.to_csv(D("data", "nearby_new_in_dr4.csv"), index=False)
    keep = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "ruwe", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
            "visibility_periods_used", "astrometry_origin", "n_dr3", "main_id", "otype", "sp_type", "plx_value", "sep_arcsec"]
    os.makedirs(D("out"), exist_ok=True)
    new[[c for c in keep if c in new.columns]].sort_values("parallax", ascending=False).to_csv(D("out", "new_in_dr4_candidates.csv"), index=False)
    print(new.astrometry_origin.value_counts().to_string())
    if "main_id" in new: print("without a SIMBAD object within 20 arcsec:", int(new.main_id.isna().sum()))
    print("Alcor companion present:", bool((new.source_id == 1565090038328509696).any()))


if __name__ == "__main__":
    main()
