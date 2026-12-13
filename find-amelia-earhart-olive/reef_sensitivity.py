#!/usr/bin/env python3
"""How much does the reef strip's flooding level (reef.py) move with the fitting choices? Varies the light
attenuation rate k, drops the gauge correction, and splits the passes into odd and even halves.
Writes out/reef_sensitivity.json"""
import os, json
import numpy as np
import reef

def main():
    when, tide, an, nir, red, blue = reef.load(); ok, sea = reef.clear_scenes(nir, red, blue); R0, R1, C0, C1 = reef.R0, reef.R1, reef.C0, reef.C1
    y = nir[:, R0:R1, C0:C1] - sea[:, None, None]; y[blue[:, R0:R1, C0:C1] > 2500] = np.nan; y = y.reshape(len(when), -1)
    wr, wc = reef.rowcol(*reef.WRECK); rr, cc = np.mgrid[R0:R1, C0:C1]; dn = (wr - rr) * 10; de = (cc - wc) * 10; strip = ((dn > 100) & (dn <= 700) & (de > 0) & (de <= 150)).ravel(); out = {}
    def run(label, sel, h):
        zb, kb, ab, r2, n = reef.fit(y[sel][:, strip], h[sel]); flat = (r2 > 0.5) & (ab > 300) & (ab < 2500) & (zb > -0.79) & (zb < 0.59)
        out[label] = dict(fitted=int(flat.sum()), z_median_m=round(float(np.median(zb[flat])), 2), z_p10_m=round(float(np.percentile(zb[flat], 10)), 2), z_p90_m=round(float(np.percentile(zb[flat], 90)), 2), k_median=float(np.median(kb[flat])), r2_median=round(float(np.median(r2[flat])), 2)); print(label, out[label])
    for name, KG in (("k free 2-10", (2.0, 3.0, 4.0, 6.0, 8.0, 10.0)), ("k=3", (3.0,)), ("k=4", (4.0,)), ("k=6", (6.0,)), ("k=8", (8.0,))):
        reef.KG = KG; run(name + " | with gauge", ok & np.isfinite(an), tide + np.nan_to_num(an)); run(name + " | tide only", ok, tide + float(np.nanmean(an[ok])))
    reef.KG = (2.0, 3.0, 4.0, 6.0, 8.0, 10.0); idx = np.where(ok)[0]; h = tide + np.where(np.isfinite(an), an, np.nanmean(an[ok]))
    for lab, sub in (("even passes", idx[::2]), ("odd passes", idx[1::2])): m = np.zeros(len(when), bool); m[sub] = True; run(lab, m, h)
    v = [x["z_median_m"] for x in out.values()]; out["range_of_medians_m"] = [min(v), max(v)]; print(out["range_of_medians_m"])
    json.dump(out, open(os.path.join(reef.O, "reef_sensitivity.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
