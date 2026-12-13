#!/usr/bin/env python3
"""A check with no fitting in it: is the reef strip wet or dry in the satellite images, by height of tide?

Everything in sections 6, 13, 14, 19, 20 and 30 turns on the height of the reef strip north of the Norwich City
wreck. reef.py measures it by fitting a curve. This script only sorts the clear Sentinel-2 passes by the sea
level at the moment of the pass and reports how bright the strip is in near infrared, which water absorbs
within a few decimetres. TIGHAR's 2006 table stands the aircraft on reef that is dry until the sea is 0.65 m
above its mean. If that were the height of this strip, it would be as bright at +0.4 m as at low tide.
Writes out/wet_or_dry.json"""
import os, json
import numpy as np
from reef import load, clear_scenes, rowcol, WRECK, R0, R1, C0, C1

H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, "out")

def main():
    when, tide, an, nir, red, blue = load(); ok, sea = clear_scenes(nir, red, blue); h = tide + np.where(np.isfinite(an), an, float(np.nanmean(an[ok])))
    wr, wc = rowcol(*WRECK); rr, cc = np.mgrid[R0:R1, C0:C1]; dn = (wr - rr) * 10; de = (cc - wc) * 10; strip = (dn > 100) & (dn <= 700) & (de > 0) & (de <= 150)
    y = nir[:, R0:R1, C0:C1] - sea[:, None, None]; y[blue[:, R0:R1, C0:C1] > 2500] = np.nan; s = np.nanmedian(y[:, strip], axis=1); p75 = np.nanpercentile(y[:, strip], 75, axis=1)
    low = ok & (h < -0.3); base = float(np.median(s[low])); out = dict(clear_passes=int(ok.sum()), strip_pixels=int(strip.sum()), brightness_at_low_tide=round(base), bins=[])
    for a, b in ((-0.8, -0.3), (-0.3, -0.1), (-0.1, 0.0), (0.0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.3, 0.45), (0.45, 0.7)):
        m = ok & (h >= a) & (h < b)
        if m.sum() == 0: continue
        ratio = float(np.median(s[m]) / base); e = dict(sea_level_m=[a, b], passes=int(m.sum()), strip_brightness_median=round(float(np.median(s[m]))), share_of_low_tide_brightness=round(ratio, 3), brightest_pass_share=round(float(s[m].max() / base), 3), upper_quartile_pixels_share=round(float(np.median(p75[m]) / base), 3))
        if 0 < ratio < 1: e["implied_water_depth_m_if_loss_is_4_to_8_per_m"] = [round(float(-np.log(ratio) / 8), 2), round(float(-np.log(ratio) / 4), 2)]
        out["bins"].append(e); print(e)
    hi = ok & (h >= 0.3); out["passes_with_sea_0p3m_or_more_above_mean"] = int(hi.sum()); out["of_those_strip_brighter_than_half_low_tide"] = int((s[hi] > 0.5 * base).sum()); out["of_those_strip_brighter_than_a_quarter"] = int((s[hi] > 0.25 * base).sum()); print({k: v for k, v in out.items() if k != "bins"})
    json.dump(out, open(os.path.join(O, "wet_or_dry.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
