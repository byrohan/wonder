#!/usr/bin/env python3
"""Refit the reef strip's flooding level (section 5) using only the passes that survive the cloud guard of
section 35. Same fit, same pixel rule, fewer passes. Writes out/refit_guarded.json"""
import os, json
import numpy as np
import reef
from reef import load, clear_scenes, rowcol, WRECK, fit, R0, R1, C0, C1, ZG
from cloud_guard import guard_mask

O = reef.O

def main():
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); good = guard_mask()
    y = nir[:, R0:R1, C0:C1] - sea[:, None, None]; y[blue[:, R0:R1, C0:C1] > 2500] = np.nan; shp = y.shape[1:]; y = y.reshape(len(when), -1)
    wr, wc = rowcol(*WRECK); rr, cc = np.mgrid[R0:R1, C0:C1]; dn = (wr - rr) * 10; de = (cc - wc) * 10; strip = (dn > 100) & (dn <= 700) & (de > 0) & (de <= 150); out = {}
    for name, base in (("all clear passes", ok), ("after the cloud guard", good)):
        for kind, sel, h in (("tide plus gauge", base & np.isfinite(an), tide + np.nan_to_num(an)), ("tide only", base, tide + float(np.nanmean(an[ok])))):
            zb, kb, ab, r2, n = [a.reshape(shp) for a in fit(y[sel], h[sel])]; flat = (r2 > 0.5) & (ab > 300) & (ab < 2500) & (zb > ZG[0] + 0.01) & (zb < ZG[-1] - 0.01); v = zb[strip & flat]
            out[f"{name}, {kind}"] = dict(passes=int(sel.sum()), strip_pixels_fitted=int(v.size), z_median_m=round(float(np.median(v)), 2), z_p10_p90_m=[round(float(x), 2) for x in np.percentile(v, [10, 90])], z_max_m=round(float(v.max()), 2)); print(name, kind, out[f"{name}, {kind}"])
    json.dump(out, open(os.path.join(O, "refit_guarded.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
