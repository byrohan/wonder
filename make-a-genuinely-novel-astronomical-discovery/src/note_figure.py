"""Figure 1 of the research note (submission/fig1.pdf): the two measurements the note rests on.

(a) Gaia DR4 RP spectrum of the companion against the best-fitting M8, L2 and L5 templates;
(b) chi-squared of every template against its published optical type;
(c, d) ground-based positions since 1999 against the Gaia DR4 proper motion.
Uses the cached template spectra written by xp_spectrum.py and the outputs of uhs_alcor_c.py.
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
D = lambda *p: os.path.join(HERE, "..", *p)
from xp_spectrum import templates, fetch_many, calibrated, fit, WAVE, TARGET, LIGHT
import uhs_alcor_c as U


def main():
    tpl = templates()
    target_row = fetch_many([TARGET], D("data", "alcor", "xp", "alcor_c_xp_continuous.parquet"))
    tab = fetch_many(tpl.source_id.tolist(), D("data", "alcor", "xp", "template_rows_light.parquet"), columns=LIGHT)
    tspec, _ = calibrated(target_row); spec, _ = calibrated(tab)
    tf, te = tspec[TARGET]
    rows = []
    for r in tpl[tpl.source_id.isin(spec)].itertuples():
        f, e = spec[r.source_id]; sn = np.nanmedian((f / e)[(WAVE > 800) & (WAVE < 950)])
        if np.isfinite(sn) and sn >= 15: rows.append(dict(name=r.name, spt=r.spt, spt_opt=r.spt_opt, source_id=int(r.source_id), chi2=fit(tf, te, f, False)[0]))
    d = pd.DataFrame(rows).sort_values("chi2").reset_index(drop=True)
    print(len(d), "templates; best:", d.head(3)[["name", "spt_opt", "chi2"]].to_dict("records"))

    plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "pdf.fonttype": 42})
    fig, ax = plt.subplots(2, 2, figsize=(7.1, 5.6))
    a = ax[0, 0]; norm = np.nanmedian(tf[(WAVE > 880) & (WAVE < 940)])
    a.fill_between(WAVE, (tf - te) / norm, (tf + te) / norm, color="0.8", lw=0)
    a.plot(WAVE, tf / norm, "k", lw=1.6, label="Alcor companion")
    first = d.groupby(np.floor(d.spt)).head(1); first = first.set_index(np.floor(first.spt))
    for k, c in ((8, "tab:orange"), (12, "tab:red"), (15, "tab:purple")):
        r = first.loc[k]; f, e = spec[int(r.source_id)]; chi2, coef, model, m = fit(tf, te, f, False)
        scale = coef[0] * np.nanmedian(np.abs(tf[m])) / np.nanmedian(np.abs(f[m]))
        a.plot(WAVE, f * scale / norm, color=c, lw=0.9, label=f"{r.spt_opt} template, $\\chi^2$ = {chi2:.0f}")
    a.set_xlim(680, 1020); a.set_ylim(-0.05, 1.75); a.set_xlabel("wavelength (nm)"); a.set_ylabel("flux (normalised at 880-940 nm)")
    a.legend(fontsize=6.5, loc="upper left", frameon=False); a.text(0.96, 0.05, "(a)", transform=a.transAxes, ha="right")

    b = ax[0, 1]
    b.scatter(d.spt - 10, d.chi2, s=14, color="tab:blue", alpha=0.8, lw=0)
    b.set_yscale("log"); b.set_xlabel("published optical type of template"); b.set_ylabel("$\\chi^2$ of fit (76 samples, 700-1000 nm)")
    b.set_xticks(range(-4, 7)); b.set_xticklabels([f"M{10 + k}" if k < 0 else f"L{k}" for k in range(-4, 7)]); b.text(0.96, 0.05, "(b)", transform=b.transAxes, ha="right")

    P = U.ground_positions(); G = U.GAIA; tt = np.linspace(1998, 2025, 100)
    style = {"2MASS image (this work)": ("tab:brown", "v", "2MASS images"), "2MASS pipeline Ks": ("tab:orange", "^", "2MASS reject table"), "SDSS": ("tab:green", "s", "SDSS"),
             "Pan-STARRS1": ("0.55", "o", "Pan-STARRS1"), "UKIRT (J, K, H)": ("tab:red", "D", "UKIRT")}
    for k, (col, pm, lab, tag) in enumerate((("dx", G["pmra"], "offset in R.A. (arcsec)", "(c)"), ("dy", G["pmdec"], "offset in Dec. (arcsec)", "(d)"))):
        c = ax[1, k]
        c.axvspan(2014.56, 2020.05, color="tab:blue", alpha=0.08, lw=0, label="Gaia DR4 observations")
        c.plot(tt, pm * (tt - G["epoch"]) / 1000, color="tab:blue", lw=1.0, label="Gaia DR4 proper motion")
        c.axhline(0, color="k", lw=0.4, ls=":")
        for s, g in P.groupby("survey", sort=False):
            colr, mk, name = style[s]
            c.scatter(g.epoch, g[col] / 1000, s=22 if s.startswith("UKIRT") else 11, color=colr, marker=mk, label=name, zorder=3, lw=0.4, edgecolor="k" if s.startswith("UKIRT") else "none")
        c.set_xlabel("year"); c.set_ylabel(lab); c.set_xlim(1998, 2025); c.text(0.96, 0.05, tag, transform=c.transAxes, ha="right")
    ax[1, 1].set_ylim(-1.0, 1.0); ax[1, 0].legend(fontsize=6.5, loc="upper left", frameon=False)
    fig.tight_layout(pad=0.6)
    os.makedirs(D("submission"), exist_ok=True)
    fig.savefig(D("submission", "fig1.pdf")); fig.savefig(D("submission", "fig1_preview.png"), dpi=170)


if __name__ == "__main__":
    main()
