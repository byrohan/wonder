"""UKIRT Hemisphere Survey detections of the Alcor companion: J (2015), K (2019), H (2023).

The 3.8 m UKIRT imaged the field with 0.4 arcsec pixels in three filters on three dates.  The survey's
public catalogue (WFCAM Science Archive, releases UHSDR1-3) holds a point source at the companion's
position in each.  This script
  1. fetches the three detections with their observation dates,
  2. compares each position with the Gaia DR4 track (proper motion + parallax), including the 2023
     detection, taken three years after the last Gaia DR4 observation,
  3. fits a proper motion to the UKIRT positions alone,
  4. turns the J, H, K magnitudes (MKO system) into absolute magnitudes, a photometric spectral type from
     the UltracoolSheet's MKO photometry, and DUSTY00/COND03 masses,
  5. draws every ground-based position since 1999 against the Gaia track.
Outputs: out/alcor_c_uhs_detections.csv, out/alcor_c_uhs.json, figures/alcor_c_position_track.png
"""
import os, re, io, json
import numpy as np, pandas as pd, requests
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.time import Time
from astropy.coordinates import get_body_barycentric

HERE = os.path.dirname(os.path.abspath(__file__))
D = lambda *p: os.path.join(HERE, "..", *p)
H = {"User-Agent": "Mozilla/5.0"}
GAIA = dict(ra=201.307924, dec=54.996947, pmra=114.554, pmdec=-11.606, plx=40.664, epoch=2017.5)
COSD = np.cos(np.deg2rad(GAIA["dec"]))
DM = 5 * np.log10(1000.0 / GAIA["plx"]) - 5
BOX = "ra BETWEEN 201.3072 AND 201.3086 AND dec BETWEEN 54.9965 AND 54.9975"
FILT = {3: "J", 4: "H", 5: "K"}


def wsa(db, sql):
    r = requests.get("http://wsa.roe.ac.uk:8080/wsa/WSASQL", headers=H, timeout=180,
                     params=dict(database=db, programmeID=107, **{"from": "source"}, formaction="freeform", sqlstmt=sql, emailAddress="",
                                 format="CSV", compress="NONE", rows=30, iFmt="CSV"))
    link = re.findall(r'href="([^"]+\.csv[^"]*)"', r.text, flags=re.I)[0]
    c = requests.get(link, headers=H, timeout=180).text
    hdr = [l for l in c.splitlines() if l.startswith("# ") and "," in l and "SELECT" not in l][-1][2:]
    rows = [l for l in c.splitlines() if l.strip() and not l.startswith("#")]
    return pd.read_csv(io.StringIO("\n".join(rows)), names=[h.strip() for h in hdr.split(",")], skipinitialspace=True)


def gaia_track(mjd):
    """Gaia DR4 position at a date, with proper motion and parallax (degrees)."""
    t = Time(mjd, format="mjd"); yr = 2000.0 + (np.asarray(mjd) - 51544.5) / 365.25
    e = get_body_barycentric("earth", t); X, Y, Z = e.x.to_value("au"), e.y.to_value("au"), e.z.to_value("au")
    a, d = np.deg2rad(GAIA["ra"]), np.deg2rad(GAIA["dec"])
    pa = GAIA["plx"] * (X * np.sin(a) - Y * np.cos(a))                                   # mas, along RA*
    pd_ = GAIA["plx"] * (X * np.cos(a) * np.sin(d) + Y * np.sin(a) * np.sin(d) - Z * np.cos(d))
    dx = GAIA["pmra"] * (yr - GAIA["epoch"]) + pa; dy = GAIA["pmdec"] * (yr - GAIA["epoch"]) + pd_
    return yr, dx, dy


def detections():
    path = D("out", "alcor_c_uhs_detections.csv")
    if not os.path.exists(path):
        q = ("SELECT d.objID, d.multiframeID, d.filterID, d.ra, d.dec, d.aperMag3, d.aperMag3Err, d.class, d.classStat, d.ppErrBits, d.ell, m.mjdObs, m.dateObs "
             "FROM uhsDetection AS d, Multiframe AS m WHERE d.multiframeID = m.multiframeID AND d." + BOX.replace(" AND dec", " AND d.dec"))
        wsa("UHSDR3", q).to_csv(path, index=False)
    d = pd.read_csv(path).rename(columns={"class": "sg_class"}); d["band"] = d.filterID.map(FILT)
    return d.sort_values("mjdObs").reset_index(drop=True)


def mko_sequence():
    u = pd.read_csv(D("data", "ref", "ucs", "ucs_Main.csv"), low_memory=False)
    num = lambda c: pd.to_numeric(u[c], errors="coerce")
    t = pd.DataFrame(dict(spt=num("sptnum_formula"), plx=num("plx_formula"), eplx=num("plxerr_formula"), J=num("J_MKO"), H=num("H_MKO"), K=num("K_MKO"),
                          unres=u["multiplesystem_unresolved_in_this_table"].astype(str)))
    t = t[(t.plx / t.eplx > 10) & (t.plx > 5) & ~t.unres.str.upper().str.startswith("Y") & (t.spt >= 6) & (t.spt <= 18)].copy()
    dm = 5 * np.log10(1000 / t.plx) - 5
    for b in "JHK": t["M_" + b] = t[b] - dm
    t["J_K"] = t.J - t.K
    return t


def type_from(t, key, value):
    g = t.dropna(subset=[key]); b = g.groupby(np.floor(g.spt))[key].agg(["median", "count", "std"]); b = b[b["count"] >= 5]
    y = np.maximum.accumulate(b["median"].values)
    return float(np.interp(value, y, b.index.values + 0.25)), b


def ground_positions():
    """Every ground-based position since 1999, as offsets (mas) from the Gaia DR4 position at 2017.5."""
    off = lambda ra, dec: ((ra - GAIA["ra"]) * COSD * 3.6e6, (dec - GAIA["dec"]) * 3.6e6)
    pts = []
    tm = json.load(open(D("out", "alcor_c_2mass.json")))
    for b in "jh": pts.append(("2MASS image (this work)", tm["epoch"], *off(tm["bands"][b]["ra"], tm["bands"][b]["dec"])))
    rj = pd.read_csv(D("out", "alcor_c_2mass_reject_table.csv")); rj = rj[(rj.rd_flg == 2) & (rj.k_snr > 50)]
    for r in rj.itertuples(): pts.append(("2MASS pipeline Ks", 2000 + (r.jdate - 2451545.0) / 365.25, *off(r.ra, r.dec)))
    pts.append(("SDSS", 2000.0 + (52402 - 51544.5) / 365.25, *off(201.30712355204, 54.9969596057432)))
    ps = pd.read_csv(D("out", "alcor_c_ps1_detections.csv"))
    for r in ps.itertuples(): pts.append(("Pan-STARRS1", r.year, *off(r.ra, r.dec)))
    d = detections()
    for r in d.itertuples(): pts.append(("UKIRT (J, K, H)", 2000.0 + (r.mjdObs - 51544.5) / 365.25, *off(r.ra, r.dec)))
    return pd.DataFrame(pts, columns=["survey", "epoch", "dx", "dy"])


def main():
    d = detections()
    yr, px, py = gaia_track(d.mjdObs.values)
    d["epoch"] = yr
    d["dx_mas"] = (d.ra - GAIA["ra"]) * COSD * 3.6e6; d["dy_mas"] = (d.dec - GAIA["dec"]) * 3.6e6
    d["res_x_mas"] = d.dx_mas - px; d["res_y_mas"] = d.dy_mas - py
    out = dict(survey="UKIRT Hemisphere Survey, WFCAM Science Archive release UHSDR3", gaia_dr4_last_observation="2020-01-20",
               detections=[dict(band=r.band, date=str(r.dateObs)[:10], epoch=float(r.epoch), mag=float(r.aperMag3), mag_err=float(r.aperMag3Err),
                                star_galaxy_class=int(r.sg_class), flags=int(r.ppErrBits), ra=float(r.ra), dec=float(r.dec),
                                offset_from_gaia_track_mas=(float(r.res_x_mas), float(r.res_y_mas))) for r in d.itertuples()])
    # ---- proper motion from UKIRT alone (three dates, 2015-2023); parallax removed with Gaia's value -------------
    t = d.epoch.values - d.epoch.mean()
    _, ppx, ppy = gaia_track(d.mjdObs.values); par_x = ppx - GAIA["pmra"] * (d.epoch.values - GAIA["epoch"]); par_y = ppy - GAIA["pmdec"] * (d.epoch.values - GAIA["epoch"])
    fx = np.polyfit(t, d.dx_mas.values - par_x, 1); fy = np.polyfit(t, d.dy_mas.values - par_y, 1)
    rx = d.dx_mas.values - par_x - np.polyval(fx, t); ry = d.dy_mas.values - par_y - np.polyval(fy, t)
    sig = 60.0                                                   # assumed per-epoch error (mas): different filters, source on a diffraction spike
    epm = sig / np.sqrt(((t - t.mean()) ** 2).sum())
    out["ukirt_only_proper_motion"] = dict(pmra=float(fx[0]), pmdec=float(fy[0]), error_each_assuming_60mas_per_epoch=float(epm), baseline_yr=float(np.ptp(d.epoch)),
                                           residual_rms_mas=(float(np.sqrt((rx ** 2).mean())), float(np.sqrt((ry ** 2).mean()))),
                                           gaia_dr4=(GAIA["pmra"], GAIA["pmdec"]), zero_motion_rejected_sigma=float(np.hypot(fx[0], fy[0]) / epm))
    # ---- photometry ----------------------------------------------------------------------------------------------
    mag = {r.band: float(r.aperMag3) for r in d.itertuples()}
    absm = {b: mag[b] - DM for b in "JHK"}
    seq = mko_sequence(); spt = {}
    for key, val in (("M_J", absm["J"]), ("M_H", absm["H"]), ("M_K", absm["K"]), ("J_K", mag["J"] - mag["K"])):
        spt[key], tab = type_from(seq, key, val)
    name = lambda s: ("M%.1f" % s) if s < 10 else ("L%.1f" % (s - 10))
    out["photometry_mko"] = dict(J=mag["J"], H=mag["H"], K=mag["K"], J_minus_K=mag["J"] - mag["K"], J_minus_H=mag["J"] - mag["H"], H_minus_K=mag["H"] - mag["K"],
                                 absolute=absm, distance_modulus=DM,
                                 type_from_each=dict((k, name(v)) for k, v in spt.items()), type_mean_of_absolute_mags=name(np.mean([spt[k] for k in ("M_J", "M_H", "M_K")])),
                                 n_reference_dwarfs=int(len(seq.dropna(subset=["M_J"]))),
                                 compare_2mass_image_photometry_this_work=dict(J=13.94, H=13.20, H_mirror=13.28, Ks_mirror=12.79))
    # ---- masses from the MKO magnitudes (model magnitudes are in the CIT system; the difference is a few hundredths) --
    from mass_model_check import read, mass_for, quantity_at
    masses = {}
    for nm, f in (("DUSTY00", "DUSTY00_models.txt"), ("COND03", "COND03_models.txt")):
        iso = read(D("data", "ref", "dusty00", f)); masses[nm] = {}
        for age in (0.3, 0.414, 0.625):
            masses[nm][f"{age} Gyr"] = {b: mass_for(iso, age, "m" + b.lower(), absm[b]) for b in "JHK"}
        masses[nm]["at_0.072_msun_414_myr"] = {b: float(quantity_at(iso, 0.414, 0.072, "m" + b.lower())) for b in "JHK"}
    out["mass_msun_from_ukirt_photometry"] = masses
    json.dump(out, open(D("out", "alcor_c_uhs.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
    # ---- figure: every ground-based position since 1999 against the Gaia track --------------------------------------
    P = ground_positions()
    fig, ax = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True)
    tt = np.linspace(1998, 2025, 200)
    col = {"2MASS image (this work)": "tab:brown", "2MASS pipeline Ks": "tab:orange", "SDSS": "tab:green", "Pan-STARRS1": "0.55", "UKIRT (J, K, H)": "tab:red"}
    for k, (c, pm, lab) in enumerate((("dx", GAIA["pmra"], "RA offset (arcsec)"), ("dy", GAIA["pmdec"], "Dec offset (arcsec)"))):
        ax[k].plot(tt, pm * (tt - GAIA["epoch"]) / 1000, color="tab:blue", lw=1.2, label="Gaia DR4 proper motion")
        ax[k].axvspan(2014.56, 2020.05, color="tab:blue", alpha=0.08, label="Gaia DR4 observations" if k == 0 else None)
        ax[k].axhline(0, color="k", lw=0.4, ls=":")
        for s, g in P.groupby("survey", sort=False):
            ax[k].scatter(g.epoch, g[c] / 1000, s=42 if s.startswith("UKIRT") else 16, color=col[s], label=s if k == 0 else None, zorder=3, edgecolor="k" if s.startswith("UKIRT") else "none")
        ax[k].set_ylabel(lab)
    ax[0].legend(fontsize=7.5, ncol=2, loc="upper left"); ax[1].set_xlabel("year"); ax[1].set_ylim(-0.9, 0.9)
    ax[0].set_title("Alcor companion: positions from four ground-based surveys against Gaia's track\n(offsets from the Gaia DR4 position at 2017.5; dotted line = no motion)", fontsize=9)
    fig.tight_layout(); fig.savefig(D("figures", "alcor_c_position_track.png"), dpi=130)


if __name__ == "__main__":
    main()
