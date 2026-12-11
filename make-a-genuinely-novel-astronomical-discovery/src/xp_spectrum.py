"""Gaia DR4 BP/RP spectrum of the Alcor companion, classified against known ultracool dwarfs.

The DataLink service returned errors for XP spectra in December 2026, so spectra are taken from the bulk
`XpContinuousMeanSpectrum` parquet files on the Gaia CDN.  Files are sorted by source_id inside each sky
region, so a binary search on the parquet footers finds the right file; only one row group is then read.

1. fetch the target's row and the rows of template dwarfs with optical spectral types (UltracoolSheet);
2. turn coefficients into calibrated spectra with GaiaXPy (DR4 configuration);
3. fit each template to the target's RP spectrum (free scale, optional smooth additive term for
   scattered light from Alcor) and read off the best-matching spectral type.
Outputs: out/alcor_c_xp_spectrum.csv, out/alcor_c_xp_classification.json, figures/alcor_c_xp_spectrum.png
"""
import os, sys, re, json, bisect, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd

warnings.filterwarnings("ignore")
import certifi
os.environ.setdefault("SSL_CERT_FILE", certifi.where())
import fsspec, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc

HERE = os.path.dirname(__file__); sys.path.insert(0, HERE)
D = lambda *p: os.path.join(HERE, "..", *p)
CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/XpContinuousMeanSpectrum/"
TARGET = 1565090038328509696
WAVE = np.arange(640.0, 1041.0, 4.0)


def file_index():
    """{region code: [files sorted]} from the product's size listing."""
    path = D("data", "alcor", "xp", "_data_file_sizes.txt")
    if not os.path.exists(path):
        import requests
        os.makedirs(os.path.dirname(path), exist_ok=True)
        open(path, "wb").write(requests.get(CDN + "_data_file_sizes.txt", headers={"User-Agent": "Mozilla/5.0"}, timeout=300).content)
    idx = {}
    for l in open(path):
        m = re.match(r"\./(data/region=([0-9AB]+)/\S+\.parquet)", l)
        if m: idx.setdefault(m.group(2), []).append(m.group(1))
    return {k: sorted(v) for k, v in idx.items()}


def region_of(source_id, regions):
    hp = source_id >> 35                               # HEALPix level-12 nested index
    base, rem = divmod(hp, 4 ** 12)
    code = "0123456789AB"[base] + "".join(str((rem >> (2 * (11 - i))) & 3) for i in range(12))
    hit = [r for r in regions if code.startswith(r)]
    return max(hit, key=len) if hit else None


LIGHT = ["source_id", "bp_n_parameters", "bp_coefficients", "bp_coefficient_errors", "bp_standard_deviation",
         "rp_n_parameters", "rp_coefficients", "rp_coefficient_errors", "rp_standard_deviation", "spec_proc_flag"]


def fetch_row(source_id, idx, fs, columns=None):
    reg = region_of(source_id, idx)
    if reg is None: return None
    files = idx[reg]

    def stats(f):
        with fs.open(CDN + f, block_size=2 ** 20, cache_type="readahead") as fh:
            md = pq.ParquetFile(fh).metadata; i = md.schema.names.index("source_id")
            return [(md.row_group(k).column(i).statistics.min, md.row_group(k).column(i).statistics.max) for k in range(md.num_row_groups)]
    lo, hi = 0, len(files) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if source_id > stats(files[mid])[-1][1]: lo = mid + 1
        else: hi = mid
    s = stats(files[lo]); k = [i for i, (a, b) in enumerate(s) if a <= source_id <= b]
    if not k: return None
    with fs.open(CDN + files[lo], block_size=8 * 2 ** 20, cache_type="readahead") as fh:
        t = pq.ParquetFile(fh).read_row_group(k[0], columns=columns)
    row = t.filter(pc.equal(t["source_id"], source_id))
    return row if row.num_rows else None


def fetch_many(ids, cache, columns=None, workers=6):
    """Rows for many sources, cached in one parquet file (rewritten every 10 sources so a stop loses little).

    columns=LIGHT skips the coefficient correlation matrices, which are 90% of each file: a template then costs
    ~15 MB of transfer instead of ~130 MB.  Its flux errors are then computed without correlations (approximate).
    """
    have = pq.read_table(cache) if os.path.exists(cache) else None
    done = set(have["source_id"].to_pylist()) if have is not None else set()
    miss_path = cache + ".missing.json"
    missing = set(json.load(open(miss_path))) if os.path.exists(miss_path) else set()
    todo = [i for i in ids if i not in done and i not in missing]
    if todo:
        idx = file_index(); fs = fsspec.filesystem("https")
        def one(i):
            for attempt in range(3):
                try: return i, fetch_row(i, idx, fs, columns)
                except Exception as e: err = e
            print("  failed", i, repr(err)[:100], flush=True); return i, "error"
        rows = [have] if have is not None else []
        def save():
            if rows: pq.write_table(pa.concat_tables(rows), cache)
            json.dump(sorted(missing), open(miss_path, "w"))
        with ThreadPoolExecutor(workers) as ex:
            for n, (i, r) in enumerate(ex.map(one, todo)):
                if isinstance(r, pa.Table): rows.append(r)
                elif r is None: missing.add(i)
                if (n + 1) % 10 == 0: save(); print(f"  fetched {n + 1}/{len(todo)}", flush=True)
        save(); have = pa.concat_tables(rows) if rows else None
    return have


def calibrated(table):
    import gaiaxpy
    df = table.to_pandas()
    for c in df.columns:
        if isinstance(df[c].iloc[0], (list, np.ndarray)): df[c] = df[c].apply(lambda v: np.asarray(v, dtype=float))
    for band in ("bp", "rp"):                     # light rows: stand-in (zero) correlations and the scalar columns GaiaXPy expects
        if f"{band}_coefficient_correlations" not in df:
            df[f"{band}_coefficient_correlations"] = df[f"{band}_coefficients"].apply(lambda v: np.zeros(len(v) * (len(v) - 1) // 2))
    out, s = gaiaxpy.calibrate(df, sampling=WAVE, save_file=False, release="dr4", truncation=False, disable_info=True)
    return {int(i): (np.asarray(f, float), np.asarray(e, float)) for i, f, e in zip(out.source_id, out.flux, out.flux_error)}, df.set_index("source_id")


def templates():
    """Known ultracool dwarfs with optical spectral types, apparently single and not young, bright enough for a usable RP spectrum.

    The sheet's Gaia ids are rounded (they pass through a float), so each is re-identified in DR4 by a narrow
    source_id range query and then checked against the sheet's position and G magnitude.
    """
    from gaia_tap import sync
    s = pd.read_csv(D("data", "ref", "ucs", "ucs_Main.csv"), low_memory=False, dtype={"sourceID_Gaia_DR3": str})
    s["spt"] = pd.to_numeric(s.sptnum_opt_formula, errors="coerce"); s["G"] = pd.to_numeric(s.G_Gaia, errors="coerce")
    ok = (s.spt.between(6, 17) & s.sourceID_Gaia_DR3.notna() & (s.G < 19.6) & (s.multiplesystem_unresolved_in_this_table == "N")
          & s.age_category.isin(["Field", "FLD-G"]) & pd.to_numeric(s.ra_epoch_Gaia, errors="coerce").notna())
    s = s[ok].copy(); s["approx_id"] = s.sourceID_Gaia_DR3.astype("int64"); s["bin"] = np.floor(s.spt).astype(int)
    s = s.sort_values("G").groupby("bin").head(9).reset_index(drop=True)
    found = []
    for i in range(0, len(s), 40):
        cond = " OR ".join(f"(source_id BETWEEN {a - 700} AND {a + 700})" for a in s.approx_id.iloc[i:i + 40])
        found.append(sync(f"SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE {cond}"))
    g = pd.concat(found, ignore_index=True)
    ids = []
    for r in s.itertuples():
        c = g[(g.source_id - r.approx_id).abs() <= 700]
        sep = np.hypot((c.ra - float(r.ra_epoch_Gaia)) * np.cos(np.deg2rad(c.dec)), c.dec - float(r.dec_epoch_Gaia)) * 3600
        c = c[(sep < 3.0) & ((c.phot_g_mean_mag - r.G).abs() < 0.3)]
        ids.append(int(c.source_id.iloc[0]) if len(c) == 1 else -1)
    s["source_id"] = ids
    s = s[s.source_id > 0]
    return s[["name", "spt", "spt_opt", "G", "source_id", "age_category"]].reset_index(drop=True)


def fit(target, terr, tmpl, baseline, lo=700.0, hi=1000.0):
    """Least-squares scale (and optional linear additive baseline) of a template to the target.  Fluxes are
    normalised first so the design matrix is well conditioned; the returned model is in the target's units."""
    m = (WAVE >= lo) & (WAVE <= hi)
    nt, nm = np.nanmedian(np.abs(target[m])), np.nanmedian(np.abs(tmpl[m]))
    cols = [tmpl[m] / nm] + ([np.ones(m.sum()), (WAVE[m] - 850.0) / 150.0] if baseline else [])
    X = np.vstack(cols).T; w = nt / terr[m]
    coef, *_ = np.linalg.lstsq(X * w[:, None], target[m] / nt * w, rcond=None)
    model = X @ coef * nt
    return float(np.sum(((target[m] - model) / terr[m]) ** 2)), coef, model, m


def ccm89(wave_nm, rv=3.1):
    """A(lambda)/A_V of Cardelli, Clayton & Mathis (1989), optical and near-infrared branches."""
    x = 1000.0 / np.asarray(wave_nm, float); y = x - 1.82
    a = np.where(x >= 1.1, 1 + 0.17699 * y - 0.50447 * y**2 - 0.02427 * y**3 + 0.72085 * y**4 + 0.01979 * y**5 - 0.77530 * y**6 + 0.32999 * y**7, 0.574 * x**1.61)
    b = np.where(x >= 1.1, 1.41338 * y + 2.28305 * y**2 + 1.07233 * y**3 - 5.38434 * y**4 - 0.62251 * y**5 + 5.30260 * y**6 - 2.09002 * y**7, -0.527 * x**1.61)
    return a + b / rv


def reddened_fit(target, terr, tmpl, lo=700.0, hi=1000.0):
    """Best chi2 of a template dimmed by interstellar extinction with A_V free between 0 and 8 mag."""
    k = ccm89(WAVE); best = (np.inf, 0.0)
    for av in np.arange(0.0, 8.01, 0.05):
        c = fit(target, terr, tmpl * 10 ** (-0.4 * av * k), False, lo, hi)[0]
        if c < best[0]: best = (c, float(av))
    return best


def type_from_chi2(d):
    """Spectral type at the minimum of a parabola through the lowest chi2 of each integer type and its neighbours."""
    by = d.groupby(np.floor(d.spt)).chi2.min(); k = by.idxmin()
    if k - 1 in by.index and k + 1 in by.index:
        a, b, c = by[k - 1], by[k], by[k + 1]; den = a - 2 * b + c
        return float(k - 0.5 * (c - a) / den) if den > 0 else float(k)
    return float(k)


def leave_one_out(tpl, spec, min_snr=15.0):
    """Classify every template with all the others, exactly as the target is classified: the scatter against the
    published optical types is the accuracy of the method."""
    rows = []
    for r in tpl.itertuples():
        f, e = spec[r.source_id]; sn = np.nanmedian((f / e)[(WAVE > 800) & (WAVE < 950)])
        if not np.isfinite(sn) or sn < min_snr: continue
        rows.append((r.source_id, r.spt, f, e))
    out = []
    for sid, spt, f, e in rows:
        d = pd.DataFrame([dict(spt=s2, chi2=fit(f, e, f2, False)[0]) for sid2, s2, f2, e2 in rows if sid2 != sid])
        out.append(dict(source_id=int(sid), true=float(spt), estimated=type_from_chi2(d)))
    return pd.DataFrame(out)


def main():
    os.makedirs(D("data", "alcor", "xp"), exist_ok=True)
    tpl = templates(); print(len(tpl), "templates; per type:", tpl.groupby(np.floor(tpl.spt)).size().to_dict())
    target_row = fetch_many([TARGET], D("data", "alcor", "xp", "alcor_c_xp_continuous.parquet"))          # full row, with correlations
    tab = fetch_many(tpl.source_id.tolist(), D("data", "alcor", "xp", "template_rows_light.parquet"), columns=LIGHT)
    tspec, meta = calibrated(target_row); spec, _ = calibrated(tab)
    tf, te = tspec[TARGET]; spec[TARGET] = (tf, te)
    pd.DataFrame(dict(wavelength_nm=WAVE, flux_W_m2_nm=tf, flux_error=te)).to_csv(D("out", "alcor_c_xp_spectrum.csv"), index=False)
    tpl = tpl[tpl.source_id.isin(spec)].reset_index(drop=True)
    # correlated errors: samples 4 nm apart are not independent (55 coefficients span the band), so chi2 is only used relatively
    res = {}
    for base in (False, True):
        rows = []
        for r in tpl.itertuples():
            f, e = spec[r.source_id]
            sn = np.nanmedian((f / e)[(WAVE > 800) & (WAVE < 950)])
            if not np.isfinite(sn) or sn < 15: continue
            chi2, coef, model, m = fit(tf, te, f, base)
            rows.append(dict(name=r.name, spt=r.spt, spt_opt=r.spt_opt, G=r.G, source_id=int(r.source_id), template_snr=float(sn), chi2=chi2,
                             baseline_fraction_at_850nm=float(coef[1] * np.nanmedian(np.abs(tf[m])) / np.interp(850, WAVE[m], model)) if base else 0.0))
        res[base] = pd.DataFrame(rows).sort_values("chi2").reset_index(drop=True)
    out = dict(target=TARGET, n_templates_used=int(len(res[False])), fit_window_nm=[700, 1000],
               target_rp_meta={k: (float(meta.loc[TARGET, k]) if "flag" not in k and "n_" not in k else int(meta.loc[TARGET, k])) for k in
                               ("rp_n_measurements", "rp_standard_deviation", "rp_chi_squared", "rp_degrees_of_freedom", "spec_proc_flag")},
               target_snr_per_4nm_800_950=float(np.median((tf / te)[(WAVE > 800) & (WAVE < 950)])))
    for base, key in ((False, "scale_only"), (True, "scale_plus_linear_baseline")):
        d = res[base]; n = int(((WAVE >= 700) & (WAVE <= 1000)).sum())
        by = d.groupby(np.floor(d.spt)).chi2.agg(["min", "median", "size"])
        est = type_from_chi2(d)
        out[key] = dict(best_templates=d.head(8).to_dict("records"), chi2_min=float(d.chi2.min()), n_samples=n,
                        min_chi2_by_type={f"{'M' if k < 10 else 'L'}{int(k if k < 10 else k - 10)}": float(v) for k, v in by["min"].items()},
                        median_chi2_by_type={f"{'M' if k < 10 else 'L'}{int(k if k < 10 else k - 10)}": float(v) for k, v in by["median"].items()},
                        n_by_type={f"{'M' if k < 10 else 'L'}{int(k if k < 10 else k - 10)}": int(v) for k, v in by["size"].items()},
                        sptnum_at_chi2_minimum=est)
        print(key, "| best:", [(x["name"], x["spt_opt"], round(x["chi2"])) for x in out[key]["best_templates"][:6]])
        print("   min chi2 by type:", {k: round(v) for k, v in out[key]["min_chi2_by_type"].items()})
        print("   median chi2 by type:", {k: round(v) for k, v in out[key]["median_chi2_by_type"].items()}, "| type at chi2 minimum: L%.1f" % (est - 10))
    out["robustness"] = {}                        # does the type survive other wavelength windows and a stricter template S/N cut?
    for lo, hi in ((700, 1000), (750, 1000), (700, 950), (780, 980), (660, 1020)):
        for snr in (15, 30):
            rows = []
            for r in tpl.itertuples():
                f, e = spec[r.source_id]; sn = np.nanmedian((f / e)[(WAVE > 800) & (WAVE < 950)])
                if np.isfinite(sn) and sn >= snr: rows.append(dict(spt=r.spt, chi2=fit(tf, te, f, False, lo, hi)[0]))
            d = pd.DataFrame(rows); best = d.sort_values("chi2").iloc[0]
            out["robustness"][f"{lo}-{hi} nm, template S/N > {snr}"] = dict(
                n_templates=int(len(d)), type_at_minimum=f"L{type_from_chi2(d) - 10:.1f}", best_template_sptnum=float(best.spt),
                chi2_min=float(best.chi2), best_M_type_chi2=float(d[d.spt < 10].chi2.min()))
    print("robustness:", sorted({v["type_at_minimum"] for v in out["robustness"].values()}))
    # Gaia's general-purpose module (GSP-Phot) instead fits a 2500 K star behind A0 = 3.67 mag of dust.  Test that
    # alternative directly: let every template be reddened by a free amount and see whether an M dwarf can match.
    rows = []
    for r in tpl.itertuples():
        f, e = spec[r.source_id]; sn = np.nanmedian((f / e)[(WAVE > 800) & (WAVE < 950)])
        if np.isfinite(sn) and sn >= 15:
            c, av = reddened_fit(tf, te, f); rows.append(dict(name=r.name, spt=r.spt, spt_opt=r.spt_opt, chi2=c, av=av))
    rd = pd.DataFrame(rows).sort_values("chi2")
    bym = rd.loc[rd.groupby(np.floor(rd.spt)).chi2.idxmin()]
    out["reddened_template_test"] = dict(
        best_by_type={f"{'M' if k < 10 else 'L'}{int(k if k < 10 else k - 10)}": dict(chi2=float(c), av=float(a), name=n) for k, c, a, n in zip(np.floor(bym.spt), bym.chi2, bym.av, bym.name)},
        best_overall=rd.head(5).to_dict("records"),
        best_M8_or_earlier=rd[rd.spt < 9].head(1).to_dict("records"), best_M9=rd[(rd.spt >= 9) & (rd.spt < 10)].head(1).to_dict("records"))
    # total Galactic reddening on this sightline (IRSA DUST service, queried 2026-12-11): E(B-V) = 0.018 (SFD), 0.016 (S&F)
    out["line_of_sight_dust"] = dict(ebv_sfd=0.0181, ebv_schlafly_finkbeiner=0.0155, gaia_gspphot_azero=3.672, gaia_gspphot_teff=2500.1,
                                     note="GSP-Phot's solution sits on its 2500 K grid edge and needs ~70 times the whole Galactic dust column")
    print("reddened fit, best per type:", {k: (round(v["chi2"]), v["av"]) for k, v in out["reddened_template_test"]["best_by_type"].items()})
    loo = leave_one_out(tpl, spec); loo["err"] = loo.estimated - loo.true
    near = loo[loo.true.between(9, 14)]
    out["leave_one_out"] = dict(n=int(len(loo)), rms_subtypes_all=float(np.sqrt(np.mean(loo.err ** 2))), median_offset_all=float(loo.err.median()),
                                n_M9_to_L4=int(len(near)), rms_subtypes_M9_to_L4=float(np.sqrt(np.mean(near.err ** 2))),
                                max_abs_error_M9_to_L4=float(near.err.abs().max()), within_1_subtype_M9_to_L4=float((near.err.abs() <= 1.0).mean()))
    loo.to_csv(D("out", "alcor_c_xp_leave_one_out.csv"), index=False)
    print("leave-one-out:", {k: (round(v, 2) if isinstance(v, float) else v) for k, v in out["leave_one_out"].items()})
    est = out["scale_only"]["sptnum_at_chi2_minimum"]; unc = max(0.5, out["leave_one_out"]["rms_subtypes_M9_to_L4"])
    out["adopted"] = dict(sptnum=est, spectral_type=f"L{est - 10:.1f}", uncertainty_subtypes=unc,
                          note="type at the chi2 minimum of the scale-only fit; uncertainty = leave-one-out rms for M9-L4 templates (at least 0.5)")
    print("adopted:", out["adopted"])
    json.dump(out, open(D("out", "alcor_c_xp_classification.json"), "w"), indent=1, default=str)
    figure(tf, te, spec, res)


def figure(tf, te, spec, res):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    d = res[False]
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    a = ax[0]; norm = np.nanmedian(tf[(WAVE > 880) & (WAVE < 940)])
    a.fill_between(WAVE, (tf - te) / norm, (tf + te) / norm, color="0.8", lw=0); a.plot(WAVE, tf / norm, "k", lw=1.8, label="Alcor companion (Gaia DR4 RP)")
    best_by = d.sort_values("chi2").groupby(np.floor(d.spt)).head(1).set_index(np.floor(d.sort_values("chi2").groupby(np.floor(d.spt)).head(1).spt))
    for k, c in ((8, "tab:orange"), (12, "tab:red"), (15, "tab:purple")):
        if k in best_by.index:
            r = best_by.loc[k]; f, e = spec[int(r.source_id)]; chi2, coef, model, m = fit(tf, te, f, False)
            scale = coef[0] * np.nanmedian(np.abs(tf[m])) / np.nanmedian(np.abs(f[m]))        # undo the normalisation inside fit()
            a.plot(WAVE, f * scale / norm, color=c, lw=1.1, label=f"{r['name']} ({r.spt_opt}), $\\chi^2$={chi2:.0f}")
    a.set_xlim(680, 1020); a.set_ylim(-0.05, 1.7); a.set_xlabel("wavelength (nm)"); a.set_ylabel("flux (normalised at 880-940 nm)"); a.legend(fontsize=8, loc="upper left")
    a.set_title("Gaia RP spectrum vs best-fitting M8, L2 and L5 templates")
    b = ax[1]
    for base, mk, lab in ((False, "o", "scale only"), (True, "s", "scale + linear baseline")):
        dd = res[base]; b.scatter(dd.spt - 10, dd.chi2, s=22, marker=mk, alpha=0.7, label=lab)
    b.set_yscale("log"); b.set_xlabel("published optical spectral type of the template"); b.set_ylabel("$\\chi^2$ of fit to the companion (700-1000 nm)")
    b.set_xticks(range(-4, 8)); b.set_xticklabels([f"M{10 + k}" if k < 0 else f"L{k}" for k in range(-4, 8)]); b.legend(fontsize=8); b.set_title("Template match vs spectral type")
    fig.tight_layout(); fig.savefig(D("figures", "alcor_c_xp_spectrum.png"), dpi=140); plt.close(fig)


if __name__ == "__main__":
    main()
