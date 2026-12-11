"""Step 1: pick Gaia DR4 variables whose light-curve *summary statistics* look
like a long, deep, isolated dimming event, and attach their basic astrometry
and photometry from gaia_source.

Selection (on gaiadr4.vari_summary, 403 M sources flagged variable):
  - at least `min_n` field-of-view transits in G, median G brighter than `gmax`
  - magnitude skewness > `skew`      (faint tail: dips, not flares)
  - max - median > `depth` mag       (a deep excursion)
  - Abbe value < `abbe`              (smooth in time: an event, not scattered
                                      outliers or short eclipses)
  - not already in the DPAC eclipsing-binary, long-period-variable, YSO,
    Cepheid, RR Lyrae or AGN tables

Usage: python src/select_candidates.py --tag s1 [--gmax 17 --depth 0.5 ...]
Writes data/cand_<tag>.csv
"""
import argparse
import os
import sys
import time

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from gaia_tap import run_async, sync  # noqa: E402

VS_COLS = """source_id, num_selected_g_fov, time_duration_g_fov, median_mag_g_fov, mean_mag_g_fov,
min_mag_g_fov, max_mag_g_fov, range_mag_g_fov, trimmed_range_mag_g_fov, std_dev_mag_g_fov,
skewness_mag_g_fov, kurtosis_mag_g_fov, abbe_mag_g_fov, mad_mag_g_fov, iqr_mag_g_fov,
stetson_mag_g_fov, std_dev_over_rms_err_mag_g_fov, outlier_median_g_fov,
num_selected_bp, median_mag_bp, range_mag_bp, skewness_mag_bp, abbe_mag_bp,
num_selected_rp, median_mag_rp, range_mag_rp, skewness_mag_rp, abbe_mag_rp,
pearson_mag_g_bp, pearson_mag_g_rp, pearson_mag_bp_rp,
in_vari_classifier_result, in_vari_short_timescale, in_vari_eclipsing_binary,
in_vari_long_period_variable, in_vari_yso, in_vari_rotation_modulation, in_vari_microlensing,
in_vari_compact_companion, in_vari_agn, in_vari_cepheid, in_vari_rrlyrae, in_vari_unsupervised"""

GS_COLS = """source_id, ra, dec, l, b, parallax, parallax_error, pmra, pmdec, ruwe,
phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, phot_g_n_obs,
phot_bp_rp_excess_factor, radial_velocity, astrometric_excess_noise,
ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, duplicated_source"""


def fetch_by_id(ids, table, cols, chunk=400):
    """Indexed lookups of `cols` in `table` for a list of source_ids."""
    out = []
    ids = list(ids)
    for i in range(0, len(ids), chunk):
        sub = ",".join(str(x) for x in ids[i : i + chunk])
        q = f"SELECT {cols} FROM {table} WHERE source_id IN ({sub})"
        for attempt in range(5):
            try:
                out.append(sync(q))
                break
            except Exception as e:  # noqa: BLE001
                print(f"  retry {table} chunk {i}: {str(e)[:120]}", file=sys.stderr)
                time.sleep(5 * (attempt + 1))
        else:
            raise RuntimeError(f"{table} lookup failed")
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def fetch_gaia_source(ids, cols=GS_COLS, chunk=400):
    return fetch_by_id(ids, "gaiadr4.gaia_source", cols, chunk)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--gmax", type=float, default=17.0)
    ap.add_argument("--gmin", type=float, default=0.0)
    ap.add_argument("--min_n", type=int, default=40)
    ap.add_argument("--skew", type=float, default=1.5)
    ap.add_argument("--depth", type=float, default=0.5)
    ap.add_argument("--abbe", type=float, default=0.3)
    ap.add_argument("--keep_classified", action="store_true")
    ap.add_argument("--cols_per_query", type=int, default=8)
    a = ap.parse_args()

    where = (
        f"num_selected_g_fov >= {a.min_n} AND median_mag_g_fov < {a.gmax} "
        f"AND median_mag_g_fov >= {a.gmin} "
        f"AND skewness_mag_g_fov > {a.skew} "
        f"AND max_mag_g_fov - median_mag_g_fov > {a.depth} "
        f"AND abbe_mag_g_fov < {a.abbe} "
    )
    if not a.keep_classified:
        where += (
            "AND in_vari_eclipsing_binary = 'false' AND in_vari_long_period_variable = 'false' "
            "AND in_vari_yso = 'false' AND in_vari_cepheid = 'false' "
            "AND in_vari_rrlyrae = 'false' AND in_vari_agn = 'false' "
        )
    # The archive caps anonymous jobs at 60 s and vari_summary has no index on
    # source_id, so the same full-table scan (~30 s) is repeated for a few
    # narrow groups of columns and the pieces are merged on source_id.
    cols = [c.strip() for c in VS_COLS.replace("\n", " ").split(",") if c.strip() != "source_id"]
    vs = None
    for i in range(0, len(cols), a.cols_per_query):
        group = ", ".join(cols[i : i + a.cols_per_query])
        q = f"SELECT source_id, {group} FROM gaiadr4.vari_summary WHERE {where}"
        for attempt in range(4):
            try:
                part = run_async(q, verbose=False)
                break
            except Exception as e:  # noqa: BLE001
                print(f"  retry column group {i}: {str(e)[:100]}", file=sys.stderr)
                time.sleep(10)
        else:
            raise RuntimeError("vari_summary scan failed")
        vs = part if vs is None else vs.merge(part, on="source_id", how="outer")
        print(f"  columns {i}-{i + a.cols_per_query}: {len(part)} rows", file=sys.stderr)
    print(f"vari_summary: {len(vs)} sources pass the cuts", file=sys.stderr)
    gs = fetch_gaia_source(vs.source_id)
    df = vs.merge(gs, on="source_id", how="left")
    df["dip_depth"] = df.max_mag_g_fov - df.median_mag_g_fov
    plx = df.parallax.where(df.parallax > 0)
    import numpy as np

    df["abs_g"] = df.phot_g_mean_mag + 5 * np.log10(plx / 100.0)
    df["plx_snr"] = df.parallax / df.parallax_error
    os.makedirs("data", exist_ok=True)
    out = f"data/cand_{a.tag}.csv"
    df.to_csv(out, index=False)
    print(f"wrote {out}: {len(df)} rows, {df.ra.notna().sum()} with gaia_source match")


if __name__ == "__main__":
    main()
