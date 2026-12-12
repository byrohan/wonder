"""Put the pieces together: where is the remaining probability?

Evidence used, per 1-degree step of latitude along the 7th arc:
  R  route fit     - weight from posterior.py (pings + speed limits + fuel, constant autopilot modes)
  D  drift         - drift.py, undrogued drifters: (mean per-piece chance of reaching its beach)^3 and a penalty for
                     pieces that should then have reached Western Australia, where none were found
  S  searches      - sea floor already scanned (approximate half-widths, see SEARCHED) with a 90 % chance of
                     having seen the wreck if it was inside the scanned strip
  E  end of flight - endgame.py: unpiloted -> within about 15 nm of the arc; piloted glide -> anywhere within
                     about 100 nm of the arc
The scenario split (unpiloted vs piloted end) and the numbers marked ASSUMPTION are choices, not measurements; the
table is printed for three choices so the reader can see what depends on them.
Output: results/candidates.json, figs/candidates.png
"""
import json
from pathlib import Path

import numpy as np

import paths
import sat

HERE = Path(__file__).resolve().parent
# (south lat, north lat, half-width in nm searched either side of the arc)  -- APPROXIMATE, from public reports:
# ATSB 2014-17: about 120,000 km2 between roughly 39.4 S and 32.8 S; Ocean Infinity 2018: about 20 nm either side
# from there north to about 24.7 S; Ocean Infinity 2025-26: 7,571 km2 more inside the 33-36 S zone.
SEARCHED = [(-39.4, -32.8, 35.0), (-32.8, -24.7, 20.0)]
PD = 0.90            # ASSUMPTION: chance a scanned strip would have revealed the debris field
GLIDE_NM = 100.0     # endgame.py: reach of a piloted glide after the measured dive
UNPILOTED_NM = 15.0  # endgame.py: 99 % of unpiloted cases
N_FINDS_EFF = 10     # ASSUMPTION: 30+ pieces found, counted as 10 to allow for emptier Australian beaches
DRIFT_POWER = 3      # ASSUMPTION: the seven finds are strongly correlated; count them as three


def half_width(lat):
    for s, n, hw in SEARCHED:
        if s <= lat < n:
            return hw
    return 0.0


def main():
    post = json.loads((HERE / "results" / "posterior.json").read_text())["cases"]["+ fuel (all)"]
    e, w = np.array(post["edges"]), np.array(post["weights"])
    dr = json.loads((HERE / "results" / "drift.json").read_text())
    dlat = np.array(dr["arc_lat"]); v = dr["variants"]["undrogued"]
    gm = np.array(v["geometric_mean_p"]); ratio = np.array(v["ratio_west_australia_to_find_areas"])
    lats = np.arange(-41.0, -19.0, 1.0)                      # bin centres -40.5 ... -19.5
    cen = lats + 0.5
    R = np.array([w[(e[:-1] >= la) & (e[:-1] < la + 1.0)].sum() for la in lats])
    def drift(power):
        return (np.interp(cen, dlat, gm) / gm.max()) ** power * np.exp(-N_FINDS_EFF * np.interp(cen, dlat, ratio))
    D = drift(DRIFT_POWER)
    hw = np.array([half_width(c) for c in cen])
    t7 = sat.hms("00:19:29.416")
    lon = paths.arc_lon_v(t7, 18400.0, cen, 0.0)
    out = {"lat": cen.tolist(), "arc_lon": [float(x) for x in lon], "route_weight": R.tolist(), "drift_factor": D.tolist(), "half_width_nm": hw.tolist(), "cases": {}}
    for label, q, power, broad in (("A: 70 % unpiloted, drift counted as three finds", 0.7, 3, 0.3), ("B: 70 % unpiloted, drift ignored", 0.7, 0, 0.3),
                                   ("C: 30 % unpiloted, drift counted as three finds", 0.3, 3, 0.3), ("D: 70 % unpiloted, drift counted as one find", 0.7, 1, 0.3)):
        d = drift(power) if power else np.ones_like(D)
        # a piloted flight need not have held one autopilot mode: mix the route weight with a flat spread (ASSUMPTION: 30 %)
        Rp = (1 - broad) * R + broad * np.ones_like(R) / len(R)
        prior_u, prior_p = q * R * d, (1 - q) * Rp * d
        norm = prior_u.sum() + prior_p.sum()
        prior_u, prior_p = prior_u / norm, prior_p / norm
        un_in = prior_u * (1 - PD * (hw >= UNPILOTED_NM))                  # unpiloted, near the arc
        pi_in = prior_p * np.minimum(hw / GLIDE_NM, 1.0) * (1 - PD)        # piloted, inside the scanned strip but missed
        pi_out = prior_p * (1 - np.minimum(hw / GLIDE_NM, 1.0))            # piloted, beyond the scanned strip
        tot = un_in.sum() + pi_in.sum() + pi_out.sum()
        un_in, pi_in, pi_out = un_in / tot, pi_in / tot, pi_out / tot
        out["cases"][label] = {"p_no_find_so_far": float(tot), "near_arc_missed_or_unsearched": un_in.tolist(), "glide_inside_strip_missed": pi_in.tolist(), "glide_beyond_strip": pi_out.tolist()}
        print(f"\n{label}   (chance of the searches so far finding nothing under these assumptions: {100 * tot:.0f} %)")
        print("  what is left:  near the arc but missed or never scanned %.0f %% | glided beyond the scanned strip %.0f %% | glide, inside strip, missed %.0f %%" % (100 * un_in.sum(), 100 * pi_out.sum(), 100 * pi_in.sum()))
        print("  lat band     arc lon | near-arc  glide-beyond  | total")
        tt = un_in + pi_in + pi_out
        for k in np.argsort(-tt)[:8]:
            print(f"  {lats[k]:5.0f}..{lats[k] + 1:4.0f}  {lon[k]:6.1f}E | {100 * un_in[k]:6.1f} %  {100 * pi_out[k]:8.1f} %   | {100 * tt[k]:5.1f} %")
        for name, lo_, hi_ in (("40-39.4 S (never scanned, south end)", -41, -39.4), ("39.4-36 S", -39.4, -36), ("36-33 S", -36, -33), ("33-28 S", -33, -28), ("28-20 S", -28, -19)):
            m = (cen >= lo_) & (cen < hi_)
            print(f"    {name:<38} {100 * tt[m].sum():5.1f} %")
    (HERE / "results" / "candidates.json").write_text(json.dumps(out, indent=1))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    ax[0].plot(cen, R / R.max(), label="route fit (pings + fuel)")
    ax[0].plot(cen, D / D.max(), label="drift (real buoys) incl. no finds in Australia")
    ax[0].plot(cen, hw / 40.0, "k:", label="scanned half-width / 40 nm")
    ax[0].set_xlabel("latitude along the 7th arc"); ax[0].set_ylabel("relative weight"); ax[0].legend(fontsize=7, frameon=False)
    c = out["cases"]["D: 70 % unpiloted, drift counted as one find"]
    ax[1].bar(cen, c["near_arc_missed_or_unsearched"], width=0.9, label="near the arc: missed, or never scanned")
    ax[1].bar(cen, c["glide_beyond_strip"], width=0.9, bottom=c["near_arc_missed_or_unsearched"], label="piloted glide beyond the scanned strip")
    ax[1].set_xlabel("latitude along the 7th arc"); ax[1].set_ylabel("share of what is left (case D)"); ax[1].legend(fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(HERE / "figs" / "candidates.png", dpi=130)


if __name__ == "__main__":
    main()
