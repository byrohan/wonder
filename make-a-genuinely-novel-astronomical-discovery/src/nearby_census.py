"""Experiment E1, step 1: pull every Gaia DR4 source with a large, formally
significant parallax, in sky patches (source_id ranges) that fit the archive's 60 s job cap.

Usage: python src/nearby_census.py [--plx_min 40] [--snr 8]
Writes data/nearby_dr4.csv
"""
import argparse
import os
import sys
import time

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from gaia_tap import scan_partitioned  # noqa: E402

COLS = """source_id, designation, ra, dec, l, b, ref_epoch, parallax, parallax_error, parallax_over_error,
pmra, pmdec, pm, ruwe, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
phot_g_n_obs, phot_bp_n_obs, phot_rp_n_obs, astrometric_params, visibility_periods_used,
astrometric_n_good_obs_al, astrometric_matched_transits, astrometric_sigma5d_max,
astrometric_excess_noise, astrometric_gof_al, astrometry_origin, unreliable_astrometry,
unreliable_g_photometry, ipd_frac_multi_peak, ipd_frac_odd_win, ipd_gof_harmonic_amplitude,
blended, radial_velocity, classprob_dsc_combmod_star, phot_variable_flag"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plx_min", type=float, default=40.0)
    ap.add_argument("--snr", type=float, default=8.0)
    ap.add_argument("--out", default="data/nearby_dr4.csv")
    a = ap.parse_args()

    where = f"parallax > {a.plx_min} AND parallax_over_error > {a.snr}"
    df = scan_partitioned(COLS, "gaiadr4.gaia_source", where, level=2, workers=6)
    os.makedirs("data", exist_ok=True)
    df.to_csv(a.out, index=False)
    print(f"wrote {a.out}: {len(df)} rows")


if __name__ == "__main__":
    main()
