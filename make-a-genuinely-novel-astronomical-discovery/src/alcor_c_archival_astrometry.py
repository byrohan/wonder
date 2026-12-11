"""Proper motion of the Alcor companion from NON-Gaia data only (2MASS 1999 + SDSS 2002 + Pan-STARRS1 2010-2014).

Pan-STARRS1 DR2 single-epoch detections come from the MAST catalogue API; the 2MASS position is the one
measured by twomass_alcor_c.py.  Also dumps the Gaia DR4 table rows that describe the source.
"""
import io, os, json, sys
import numpy as np, pandas as pd, requests

HERE = os.path.dirname(__file__); sys.path.insert(0, HERE)
D = lambda *p: os.path.join(HERE, "..", *p)
SRC, ALCOR = 1565090038328509696, 1565090003967879424
PS1_OBJID = 173992013075297044
GAIA = dict(ra=201.307924, dec=54.996947, pmra=114.554, pmdec=-11.606, epoch=2017.5)
COSD = np.cos(np.deg2rad(GAIA["dec"]))
SDSS = dict(ra=201.30712355204, dec=54.9969596057432, epoch=2000.0 + (52402 - 51544.5) / 365.25, err_mas=150.0)


def ps1_detections():
    cols = "objID,ra,dec,raErr,decErr,obsTime,filterID,psfFlux,psfFluxErr,infoFlag"
    r = requests.get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv",
                     params={"ra": GAIA["ra"], "dec": GAIA["dec"], "radius": 3 / 3600, "columns": f"[{cols}]", "pagesize": 500},
                     headers={"User-Agent": "Mozilla/5.0"}, timeout=180)
    d = pd.read_csv(io.StringIO(r.text)); d = d[(d.objID == PS1_OBJID) & (d.psfFlux > 0)].copy()
    d["year"] = 2000.0 + (d.obsTime - 51544.5) / 365.25
    d["band"] = d.filterID.map({1: "g", 2: "r", 3: "i", 4: "z", 5: "y"})
    d["mag_ab"] = -2.5 * np.log10(d.psfFlux / 3631.0)
    return d.sort_values("obsTime")


def twomass_reject_ks():
    """Ks-only detections in the 2MASS Survey Point Source Reject Table near the predicted position.

    The object is not in the 2MASS Point Source Catalog (it sits on Alcor's diffraction spike), but the survey
    pipeline did extract it, in Ks, on each of the three nights the field was scanned.  Rows are cached in out/.
    """
    import io, requests
    path = D("out", "alcor_c_2mass_reject_table.csv")
    if not os.path.exists(path):
        q = "SELECT * FROM pt_src_rej WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 201.306912, 54.997006, 0.0038889)) = 1"
        open(path, "w").write(requests.get("https://irsa.ipac.caltech.edu/TAP/sync", params={"QUERY": q, "FORMAT": "CSV"}, timeout=180).text)
    d = pd.read_csv(path)
    d = d[(d.rd_flg == 2) & (d.k_snr > 50)].copy()                    # Ks-only, high S/N: the three detections of the object
    d["epoch"] = 2000.0 + (d.jdate - 2451545.0) / 365.25
    return d.sort_values("jdate")


def linfit(t, y, e):
    A = np.vstack([np.ones_like(t), t]).T / e[:, None]; cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (y / e)
    return p, np.sqrt(np.diag(cov))


def main():
    out = {}
    d = ps1_detections(); d.to_csv(D("out", "alcor_c_ps1_detections.csv"), index=False)
    x = (d.ra.values - GAIA["ra"]) * COSD * 3600e3; y = (d.dec.values - GAIA["dec"]) * 3600e3; t = d.year.values - 2012.0
    # empirical per-epoch error: scatter about a straight line (the catalogue errors ignore the bright-star halo)
    ex = np.full(len(d), 100.0); ey = ex.copy()
    for _ in range(3):
        px, _ = linfit(t, x, ex); py, _ = linfit(t, y, ey)
        ex[:] = max(1.4826 * np.median(np.abs(x - px[0] - px[1] * t)), 20); ey[:] = max(1.4826 * np.median(np.abs(y - py[0] - py[1] * t)), 20)
    keep = (np.abs(x - px[0] - px[1] * t) < 3 * ex) & (np.abs(y - py[0] - py[1] * t) < 3 * ey)
    px, epx = linfit(t[keep], x[keep], ex[keep]); py, epy = linfit(t[keep], y[keep], ey[keep])
    out["ps1"] = dict(n_detections=int(len(d)), n_used=int(keep.sum()), bands=d.band.value_counts().to_dict(), years=(float(d.year.min()), float(d.year.max())),
                      per_epoch_scatter_mas=(float(ex[0]), float(ey[0])), pmra_ps1_only=(float(px[1]), float(epx[1])), pmdec_ps1_only=(float(py[1]), float(epy[1])),
                      median_mag_ab={b: float(g.mag_ab.median()) for b, g in d.groupby("band")},
                      mag_scatter={b: float(g.mag_ab.std()) for b, g in d.groupby("band") if len(g) > 1})
    tm = json.load(open(D("out", "alcor_c_2mass.json")))
    tx = np.array([(tm["bands"][b]["ra"] - GAIA["ra"]) * COSD * 3600e3 for b in "jh"]); ty = np.array([(tm["bands"][b]["dec"] - GAIA["dec"]) * 3600e3 for b in "jh"])
    E2 = 350.0     # 2MASS centroid error on the streak (mas), from J/H difference and injection tests
    # SDSS DR17 PhotoObjAll objID 1237659133814767646 (run 3180, MJD 52402): position only; its photometry is ruined by Alcor's halo
    sx = (SDSS["ra"] - GAIA["ra"]) * COSD * 3600e3; sy = (SDSS["dec"] - GAIA["dec"]) * 3600e3; ts = SDSS["epoch"] - 2012.0
    out["sdss"] = dict(SDSS, residual_vs_gaia_ephemeris_mas=(float(sx - (SDSS["epoch"] - GAIA["epoch"]) * GAIA["pmra"]), float(sy - (SDSS["epoch"] - GAIA["epoch"]) * GAIA["pmdec"])),
                       offset_from_2017p5_position_mas=(float(sx), float(sy)))
    T = np.concatenate([t[keep], [tm["epoch"] - 2012.0] * 2, [ts]])
    px2, epx2 = linfit(T, np.concatenate([x[keep], tx, [sx]]), np.concatenate([ex[keep], [E2, E2], [SDSS["err_mas"]]]))
    py2, epy2 = linfit(T, np.concatenate([y[keep], ty, [sy]]), np.concatenate([ey[keep], [E2, E2], [SDSS["err_mas"]]]))
    out["non_gaia_proper_motion"] = dict(pmra=(float(px2[1]), float(epx2[1])), pmdec=(float(py2[1]), float(epy2[1])), baseline_yr=float(T.max() - T.min()),
                                         gaia_dr4=(GAIA["pmra"], GAIA["pmdec"]))
    out["zero_motion_rejected_sigma"] = float(np.hypot(px2[1] / epx2[1], py2[1] / epy2[1]))
    pred = lambda yr: ((yr - GAIA["epoch"]) * GAIA["pmra"], (yr - GAIA["epoch"]) * GAIA["pmdec"])
    # 2MASS pipeline detections (reject table, Ks): three nights, used here as an independent check and a sensitivity test
    k = twomass_reject_ks()
    kx = (k.ra.values - GAIA["ra"]) * COSD * 3600e3; ky = (k.dec.values - GAIA["dec"]) * 3600e3; kt = k.epoch.values - 2012.0
    kpx, kpy = pred(k.epoch.values)
    EK = 300.0                                                         # catalogue error is ~110 mas; allow for the pull of the spike
    T3 = np.concatenate([T, kt])
    px3, epx3 = linfit(T3, np.concatenate([x[keep], tx, [sx], kx]), np.concatenate([ex[keep], [E2, E2], [SDSS["err_mas"]], [EK] * len(k)]))
    py3, epy3 = linfit(T3, np.concatenate([y[keep], ty, [sy], ky]), np.concatenate([ey[keep], [E2, E2], [SDSS["err_mas"]], [EK] * len(k)]))
    out["twomass_reject_table_ks"] = dict(
        n_nights=int(len(k)), dates=k.xdate.tolist(), ks_mag=[float(v) for v in k.k_m], ks_err=[float(v) for v in k.k_msigcom], ks_snr=[float(v) for v in k.k_snr],
        ks_mean=float(k.k_m.mean()), ks_scatter=float(k.k_m.std()), cc_flg=k.cc_flg.astype(str).tolist(),
        residual_vs_gaia_ephemeris_mas=[(float(a - b), float(c - e)) for a, b, c, e in zip(kx, kpx, ky, kpy)],
        offset_from_2017p5_position_mas=[(float(a), float(c)) for a, c in zip(kx, ky)],
        non_gaia_proper_motion_including_these=dict(pmra=(float(px3[1]), float(epx3[1])), pmdec=(float(py3[1]), float(epy3[1])),
                                                    zero_motion_rejected_sigma=float(np.hypot(px3[1] / epx3[1], py3[1] / epy3[1]))))
    # UKIRT Hemisphere Survey (J 2015, K 2019, H 2023; see uhs_alcor_c.py): a fourth telescope, reaching three years past Gaia DR4
    uhs_path = D("out", "alcor_c_uhs_detections.csv")
    if os.path.exists(uhs_path):
        u = pd.read_csv(uhs_path); ut = 2000.0 + (u.mjdObs.values - 51544.5) / 365.25 - 2012.0
        ux = (u.ra.values - GAIA["ra"]) * COSD * 3600e3; uy = (u.dec.values - GAIA["dec"]) * 3600e3
        EU = 100.0                                                     # mas; covers the 0.09 arcsec offset in Dec common to all three and the parallax
        T4 = np.concatenate([T, ut])
        px4, epx4 = linfit(T4, np.concatenate([x[keep], tx, [sx], ux]), np.concatenate([ex[keep], [E2, E2], [SDSS["err_mas"]], [EU] * len(u)]))
        py4, epy4 = linfit(T4, np.concatenate([y[keep], ty, [sy], uy]), np.concatenate([ey[keep], [E2, E2], [SDSS["err_mas"]], [EU] * len(u)]))
        out["non_gaia_proper_motion_with_ukirt"] = dict(pmra=(float(px4[1]), float(epx4[1])), pmdec=(float(py4[1]), float(epy4[1])), baseline_yr=float(T4.max() - T4.min()),
                                                        zero_motion_rejected_sigma=float(np.hypot(px4[1] / epx4[1], py4[1] / epy4[1])),
                                                        difference_from_gaia_sigma=(float((px4[1] - GAIA["pmra"]) / epx4[1]), float((py4[1] - GAIA["pmdec"]) / epy4[1])))
    # position residuals of every archival epoch with respect to the Gaia DR4 ephemeris
    rx = x - pred(d.year.values)[0]; ry = y - pred(d.year.values)[1]
    out["ps1_residual_vs_gaia_ephemeris_mas"] = dict(median=(float(np.median(rx)), float(np.median(ry))), rms=(float(rx.std()), float(ry.std())))
    try:
        from gaia_tap import sync
        tabs = {}
        tabs["gaia_source"] = sync(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({SRC},{ALCOR})").to_dict("records")
        tabs["gbms"] = sync(f"SELECT source_id, r_med_geo, mg_r_med_geo, banyan_best_hyp, banyan_best_group_prob, v_tan_med FROM gaiadr4.gbms WHERE source_id={SRC}").to_dict("records")
        tabs["gbms_multiples"] = sync(f"SELECT * FROM gaiadr4.gbms_multiples WHERE source_id1={SRC} OR source_id2={SRC}").astype(str).to_dict("records")
        tabs["ap_xp"] = sync(f"SELECT source_id, teff_espucd, teff_espucd_uncertainty, flags_espucd FROM gaiadr4.ap_xp WHERE source_id={SRC}").to_dict("records")
        tabs["ap_class"] = sync(f"SELECT source_id, classlabel_uca, classprob_dsc_combmod_star FROM gaiadr4.ap_class WHERE source_id={SRC}").to_dict("records")
        tabs["dr3"] = sync(f"SELECT source_id, parallax, pmra, astrometric_params_solved, visibility_periods_used, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE source_id={SRC}").to_dict("records")
        json.dump(tabs, open(D("out", "alcor_c_gaia_dr4_rows.json"), "w"), indent=1, default=str)
        out["gaia_rows_saved"] = True
    except Exception as e:
        out["gaia_rows_saved"] = str(e)[-200:]
    json.dump(out, open(D("out", "alcor_c_archival_astrometry.json"), "w"), indent=1); print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
