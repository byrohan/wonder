#!/usr/bin/env python3
"""Then where?  If the aircraft came down at sea near Howland, which seabed is most likely and still unsearched.

This is a model, not a position. It joins pieces already published in this challenge and says what each
one does to the map:

  arrival     where the aircraft was when its crew believed they had reached Howland: along the 157/337
              line from the four navigation cases of the cobalt folder's lateral.py (R25), across the line
              from the error of a sun line carried forward by dead reckoning.
  search      after that, legs up and down the line ("running north and south"), with turns at unknown
              times, until the fuel ended.
  fuel        the end comes either soon after the last message at 2013 GMT ("gas is running low"; the other
              Itasca log has "only 1/2 hour left" at 1912) or when the fuel model of the cobalt folder's
              endgame.py runs dry.
  radio       the Itasca logged strength 4 at 1815 GMT and strength 5 at 1912, 1928 and 2013. Each strength-5
              position must give at least the ground-wave field of the 1815 position (R97).
  not seen    nobody on Howland, the Itasca or Baker saw or heard an aircraft, and its crew saw no island.
              Tracks that pass close are down-weighted.
  sonar       the grey mosaic of the published Nauticos/Waitt chart (stated 3,610 square nm), registered on
              the chart's own Howland and Baker marks. A wreck inside it would have been found with
              probability PD.

Every choice above is varied one at a time; out/where.json has the result of each variant, and the README
says which conclusions survive all of them.

Reads the chart from nauticos.com (0.8 MB), the cobalt folder's wind files (run its fetch_20cr.py first)
and out/strength.json.  Writes out/where.json, out/where_blocks.csv, out/where_map.png.
"""
import json
import os
import sys

import numpy as np

H = os.path.dirname(os.path.abspath(__file__))
O = os.path.join(H, "out")
D = os.path.join(H, "data", "nauticos")
COB = os.path.join(os.path.dirname(H), "find-amelia-earhart-cobalt")
CHART = "https://nauticos.com/wp-content/uploads/2024/01/2021-06-Amelia_Chart.jpg"

HOWLAND = (0.8067, -176.6167)
BAKER = (0.1936, -176.4769)
NM_PER_DEG = 60.0
U337 = np.array([np.sin(np.radians(337.0)), np.cos(np.radians(337.0))])   # unit vector toward 337, (east, north)
U067 = np.array([np.sin(np.radians(67.0)), np.cos(np.radians(67.0))])     # across the line, toward 067
U078 = np.array([np.sin(np.radians(78.0)), np.cos(np.radians(78.0))])     # the inbound course
BAKER_XY = np.array([(BAKER[1] - HOWLAND[1]) * NM_PER_DEG * np.cos(np.radians(0.5)), (BAKER[0] - HOWLAND[0]) * NM_PER_DEG])
WIND_U, WIND_V, WIND_SD = -14.5, -1.3, 5.0        # kt at 1,000 ft near Howland, 20CRv3 (cobalt out/winds_summary.json)

CELL = 2.0                                        # nm
X_EDGES = np.arange(-180.0, 180.0 + CELL, CELL)
Y_EDGES = np.arange(-260.0, 300.0 + CELL, CELL)
SCENARIOS = ("forecast/no-fix", "forecast/fix", "measured/fix", "forecast/late-fix")
T_1815, T_S5 = 18.25, (19.2, 19.47, 20.22)
T_LAST = 20.22
BOX = (80.0, 120.0, 20.0)                         # the densest unsearched patch of the baseline, in line coordinates

BASE = dict(
    scen_weights=(0.25, 0.25, 0.25, 0.25),
    across_sd=10.0,            # nm, error of the line of position across the line
    across_mean=0.0,           # nm toward 067: positive means the aircraft overshot, negative that it fell short
    leg_mean=(0.25, 0.75),     # hours; each aircraft's mean leg length is drawn from this range
    first_north=0.5,           # chance the first leg is flown toward 337
    reversals=True,
    drift_mean=0.0, drift_sd=4.0,   # kt across the line, toward 067 (wind not allowed for)
    soon_share=0.5,            # share of aircraft whose fuel ends 2 to 45 minutes after the last message
    strength_margin_db=0.0,    # strength-5 field minus the 1815 field must be at least this; None switches the test off
    see=(0.9, 5.0, 15.0),      # chance of being seen or seeing Howland inside 5 nm, falling to zero at 15 nm
    see_baker=(0.6, 3.0, 10.0),
    pd=0.9,                    # chance the sonar searches would have found a wreck inside the grey area
    erode=0, registration="islands",
    s5_window=None,            # (nearest, farthest nm from Howland, which strength-5 calls): an absolute reading of strength 5
    surface=None,
    glare=None,
    silence=None)              # (chance of a call at :15, at :45, chance the Itasca would log it, audible range nm): no call after 2013                # (reach from the east side, reach from the west side): the island is easier to see down-sun              # (chance, along from, along to, half width): the Itasca's surface search of 2-3 July (R33)
VARIANTS = {
    "baseline": {},
    "navigation: no fix after Nukumanu": dict(scen_weights=(1, 0, 0, 0)),
    "navigation: one star fix": dict(scen_weights=(0, 1, 0, 0)),
    "navigation: wind measured at the fix": dict(scen_weights=(0, 0, 1, 0)),
    "navigation: late fix": dict(scen_weights=(0, 0, 0, 1)),
    "across-line error 5 nm": dict(across_sd=5.0),
    "across-line error 20 nm": dict(across_sd=20.0),
    "short legs (8-20 min)": dict(leg_mean=(0.13, 0.33)),
    "long legs (45-90 min)": dict(leg_mean=(0.75, 1.5)),
    "first leg north (80%)": dict(first_north=0.8),
    "first leg south (80%)": dict(first_north=0.2),
    "one way north, no turning back": dict(first_north=1.0, reversals=False),
    "one way south, no turning back": dict(first_north=0.0, reversals=False),
    "drift east 4 kt (forecast wind believed)": dict(drift_mean=4.0),
    "drift west-south-west 14 kt (157/337 flown as a heading)": dict(drift_mean=-14.0),
    "fuel ends soon after 2013 (all)": dict(soon_share=1.0),
    "fuel lasts as the fuel model says (all)": dict(soon_share=0.0),
    "no radio-strength test": dict(strength_margin_db=None),
    "radio: 6 dB stronger than at 1815": dict(strength_margin_db=6.0),
    "poor visibility (seen inside 3 nm, never beyond 8)": dict(see=(0.9, 3.0, 8.0), see_baker=(0.6, 2.0, 6.0)),
    "good visibility (seen inside 8 nm, never beyond 20)": dict(see=(0.9, 8.0, 20.0), see_baker=(0.6, 5.0, 14.0)),
    "sonar finds 70% inside the grey": dict(pd=0.7),
    "sonar finds 98% inside the grey": dict(pd=0.98),
    "grey area shrunk by one pixel all round": dict(erode=1),
    "chart registered as in R108 (4.7212 px/nm, 0.816 deg)": dict(registration="r108"),
}

# Section 54: readings of the radio and the surface search that are not one-at-a-time changes of a guess.
EXTRA = {
    "radio: one full strength step (9 dB) above the 1815 level": dict(strength_margin_db=9.0),
    "Nauticos/Collins reading: within 87 nm (100 statute miles) at every strength-5 call": dict(s5_window=(0.0, 87.0, "all")),
    "the same reading in nautical miles: within 100 nm": dict(s5_window=(0.0, 100.0, "all")),
    "TIGHAR 'donut' reading: 80 to 210 nm away at the 2013 call": dict(s5_window=(80.0, 210.0, "last"), strength_margin_db=None),
    "within 87 nm, and the fuel ends soon after 2013": dict(s5_window=(0.0, 87.0, "all"), soon_share=1.0),
    "within 87 nm, fuel ends soon, and afloat for the Itasca to find (50%)": dict(s5_window=(0.0, 87.0, "all"), soon_share=1.0, surface=(0.5, -7.0, 60.0, 7.0)),
    "baseline plus afloat for the Itasca to find (50%)": dict(surface=(0.5, -7.0, 60.0, 7.0)),
    "sun glare: Howland seen from 20 nm on its east side, 8 nm on its west": dict(glare=(20.0, 8.0)),
    "within 87 nm, fuel ends soon, and sun glare": dict(s5_window=(0.0, 87.0, "all"), soon_share=1.0, glare=(20.0, 8.0)),
}
# Section 55: east or west.  The close reading with the aircraft's line shifted across (toward 067 is positive, so
# negative means it fell short of Howland and positive that it overshot), with and without the sun-glare asymmetry.
CLOSE = dict(s5_window=(0.0, 87.0, "all"), soon_share=1.0)
EASTWEST = {}
for _g, _gn in (((20.0, 8.0), "sun glare"), (None, "no glare")):
    for _m in (-20.0, -10.0, 0.0, 10.0, 20.0):
        EASTWEST["close reading, %s, line %+d nm" % (_gn, _m)] = dict(CLOSE, glare=_g, across_mean=_m)
EXTRA.update(EASTWEST)
# Section 56: the silence.  The Itasca logged a watch on 3105 and 6210 from 2014 GMT on and heard nothing.  Over the
# last three hours the aircraft was heard at 3 of 3 quarter-past slots and 1 of 3 quarter-to slots (rule of succession:
# 0.8 and 0.4).  The fuel is left to the endurance model alone (no share forced to end soon).
SIL = (0.8, 0.4, 0.9, 150.0)
SILENCE = {
    "no silence test, endurance model alone": dict(soon_share=0.0),
    "silence": dict(soon_share=0.0, silence=SIL),
    "silence, half as likely to call": dict(soon_share=0.0, silence=(0.4, 0.2, 0.9, 150.0)),
    "silence, audible only to 100 nm": dict(soon_share=0.0, silence=(0.8, 0.4, 0.9, 100.0)),
    "silence, audible to 200 nm": dict(soon_share=0.0, silence=(0.8, 0.4, 0.9, 200.0)),
    "silence, within 87 nm": dict(soon_share=0.0, silence=SIL, s5_window=(0.0, 87.0, "all")),
    "silence, within 87 nm, sun glare": dict(soon_share=0.0, silence=SIL, s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0)),
    "silence, within 87 nm, sun glare, line -20 nm": dict(soon_share=0.0, silence=SIL, s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0), across_mean=-20.0),
    "silence, within 87 nm, sun glare, line +20 nm": dict(soon_share=0.0, silence=SIL, s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0), across_mean=20.0),
    "silence, one way north": dict(soon_share=0.0, silence=SIL, reversals=False, first_north=1.0),
    "silence, one way south": dict(soon_share=0.0, silence=SIL, reversals=False, first_north=0.0),
}
# Section 58: everything tested so far in one map.  Section 57: by day 6210 kHz came back down at every distance,
# so the silence is applied at any range.  The side is unknown (section 55): the spread across the line is widened
# from 10 nm to 18 (10 of measurement and 15 of unknown offset).
ANY = (0.8, 0.4, 0.9, 2000.0)
CONS = {
    "consolidated": dict(soon_share=0.0, silence=ANY, s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0), across_sd=18.0),
    "consolidated, side spread 10 nm": dict(soon_share=0.0, silence=ANY, s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0)),
    "consolidated, within 100 nm": dict(soon_share=0.0, silence=ANY, s5_window=(0.0, 100.0, "all"), glare=(20.0, 8.0), across_sd=18.0),
    "consolidated, no radio range": dict(soon_share=0.0, silence=ANY, glare=(20.0, 8.0), across_sd=18.0),
    "consolidated, half as likely to call": dict(soon_share=0.0, silence=(0.4, 0.2, 0.9, 2000.0), s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0), across_sd=18.0),
    "consolidated, no glare": dict(soon_share=0.0, silence=ANY, s5_window=(0.0, 87.0, "all"), across_sd=18.0),
    "consolidated, one way north": dict(soon_share=0.0, silence=ANY, s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0), across_sd=18.0, reversals=False, first_north=1.0),
    "consolidated, one way south": dict(soon_share=0.0, silence=ANY, s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0), across_sd=18.0, reversals=False, first_north=0.0),
    "consolidated, call rates from the whole night": dict(soon_share=0.0, silence=(0.78, 0.25, 0.9, 2000.0), s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0), across_sd=18.0),
    "consolidated, silence heard only to 150 nm": dict(soon_share=0.0, silence=SIL, s5_window=(0.0, 87.0, "all"), glare=(20.0, 8.0), across_sd=18.0),
}
SILENCE.update(CONS)
EXTRA.update(SILENCE)
SLOTS = ((20.75, 1), (21.25, 0), (21.75, 1), (22.25, 0), (22.75, 1), (23.25, 0))     # GMT hours; 1 marks a quarter-to slot
T_BINS = np.array([20.22, 20.75, 21.25, 21.75, 22.25, 23.25, 27.01])
AREAS = {   # three candidate areas in line coordinates: along from, along to, across from, across to (nm); grey cells are left out
    "north box (80 to 120 nm up the line, 20 nm either side)": (80.0, 120.0, -20.0, 20.0),
    "east strip (40 nm SSE to 80 nm NNW of Howland, 5 to 30 nm east of the line)": (-40.0, 80.0, 5.0, 30.0),
    "south box (40 to 100 nm down the line, 25 nm either side)": (-100.0, -40.0, -25.0, 25.0),
}


# ---------------------------------------------------------------------------------------------- chart
def chart_mask(registration="islands", erode=0):
    """Fraction of each grid cell that lies on the chart's grey sonar mosaic."""
    from PIL import Image
    from scipy.ndimage import binary_erosion, label
    p = os.path.join(D, "chart.jpg")
    if not os.path.exists(p):
        import requests
        os.makedirs(D, exist_ok=True)
        r = requests.get(CHART, headers={"User-Agent": "research-script/1.0"}, timeout=120)
        r.raise_for_status()
        open(p, "wb").write(r.content)
    a = np.array(Image.open(p).convert("RGB")).astype(float)
    r_, g_, b_ = a[..., 0], a[..., 1], a[..., 2]
    ys, xs = np.where((g_ > r_ + 25) & (g_ > b_ + 25))                   # the green dot that marks Howland
    m = (xs > 520) & (xs < 590) & (ys > 430) & (ys < 490)
    how = np.array([xs[m].mean(), ys[m].mean()])
    sub = a[630:645, 583:600].mean(2)                                    # the bright spot that marks Baker
    wgt = np.clip(sub - 100, 0, None)
    yy, xx = np.mgrid[630:645, 583:600]
    bak = np.array([(xx * wgt).sum() / wgt.sum(), (yy * wgt).sum() / wgt.sum()])
    d_px = bak - how
    scale = float(np.hypot(*d_px) / np.hypot(*BAKER_XY))                  # pixels per nm
    # Baker's bearing from Howland on the chart minus its true bearing: how far the chart is turned clockwise
    rot = float(np.degrees(np.arctan2(BAKER_XY[0], -BAKER_XY[1]) - np.arctan2(d_px[0], d_px[1])))
    fit = dict(howland_px=[round(float(v), 2) for v in how], baker_px=[round(float(v), 2) for v in bak],
               px_per_nm=round(scale, 4), clockwise_deg=round(rot, 3))
    if registration == "r108":
        scale, rot = 4.7212, 0.816
    if registration == "outline":                                         # chart_fit.py: the mosaic placed by the outline of the 2009 ground
        f = json.load(open(os.path.join(O, "chart_fit.json")))["outline_fit"]
        scale, rot = f["px_per_nm"], f["clockwise_deg"]
        how = how + np.array(f["shift_px"])
        fit.update(px_per_nm=scale, clockwise_deg=rot, howland_px=[round(float(v), 2) for v in how])
    grey = (np.ptp(a, 2) < 20) & (a.mean(2) > 45)
    lab, _ = label(grey)
    sizes = np.bincount(lab.ravel())
    sizes[0] = 0
    grey = lab == sizes.argmax()
    if erode:
        grey = binary_erosion(grey, iterations=erode)
    fit["grey_area_sq_nm"] = round(float(grey.sum() / scale ** 2))
    th = np.radians(rot)
    k = 5                                                                 # sub-samples per cell side
    off = (np.arange(k) + 0.5) / k * CELL
    cov = np.zeros((len(Y_EDGES) - 1, len(X_EDGES) - 1))
    for oy in off:
        for ox in off:
            X, Y = np.meshgrid(X_EDGES[:-1] + ox, Y_EDGES[:-1] + oy)
            px = how[0] + scale * (X * np.cos(th) + Y * np.sin(th))
            py = how[1] - scale * (-X * np.sin(th) + Y * np.cos(th))
            ix, iy = np.round(px).astype(int), np.round(py).astype(int)
            ok = (ix >= 0) & (ix < a.shape[1]) & (iy >= 0) & (iy < a.shape[0])
            cov[ok] += grey[iy[ok], ix[ok]]
    return cov / k ** 2, fit


# -------------------------------------------------------------------------------------------- arrival
def arrivals(n=60000):
    """nm along the line (toward 337) where each simulated flight meets it, for the four navigation cases."""
    cache = os.path.join(O, "where_arrivals.npz")
    if os.path.exists(cache):
        z = np.load(cache)
        return {s: z[s.replace("/", "_")] for s in SCENARIOS}
    sys.path.insert(0, COB)
    os.environ.pop("STEAMER_POS", None)
    import lateral
    lateral.N = n
    out = {}
    for s in SCENARIOS:
        al = lateral.run(s, detail=True)["along"]
        out[s] = al[~np.isnan(al)].astype("float32")
        print("arrival", s, len(out[s]), np.round(np.percentile(out[s], [5, 50, 95]), 1))
    np.savez_compressed(cache, **{s.replace("/", "_"): v for s, v in out.items()})
    return out


def field():
    t = json.load(open(os.path.join(O, "strength.json")))["ground_wave_3105kHz_sea"]
    d, e = np.array(t["nm"], float), np.array(t["dB_uV_per_m_10W"], float)
    return lambda x: np.interp(np.clip(x, d[0], d[-1]), d, e)


DRY_Q = ((0.0, 20.25), (0.05, 20.5), (0.25, 21.4), (0.5, 22.4), (0.75, 23.7), (0.95, 25.7), (1.0, 27.0))   # cobalt out/endgame.json


def simulate(along, P, rng, E):
    """Fly every aircraft from its arrival to the end of its fuel.  Returns end points (east, north of Howland, nm) and weights."""
    n = len(along)
    t_arr = rng.uniform(18.75, 19.2, n)                    # reaches the believed line between 1845 and the 1912 call
    across = rng.normal(P["across_mean"], P["across_sd"], n)
    p0 = along[:, None] * U337 + across[:, None] * U067
    v = rng.normal(125.0, 8.0, n)
    wu = WIND_U + rng.normal(0, WIND_SD / 1.414, n)
    wv = WIND_V + rng.normal(0, WIND_SD / 1.414, n)
    w_along = wu * U337[0] + wv * U337[1]
    g_in = rng.normal(130.0, 8.0, n) + wu * U078[0] + wv * U078[1]
    drift = rng.normal(P["drift_mean"], P["drift_sd"], n)
    soon = rng.random(n) < P["soon_share"]
    q = rng.random(n)
    t_dry = np.interp(q, [a for a, _ in DRY_Q], [b for _, b in DRY_Q])
    t_end = np.where(soon, T_LAST + rng.uniform(2 / 60, 0.75, n), np.maximum(t_dry, T_LAST + 1 / 60))
    lo, hi = P["leg_mean"]
    leg = rng.uniform(lo, hi, n)
    direction = np.where(rng.random(n) < P["first_north"], 1.0, -1.0)
    next_turn = t_arr + rng.gamma(4.0, leg / 4.0)
    pos = p0.copy()
    cpa_h = np.full(n, 1e9)
    cpa_b = np.full(n, 1e9)
    side = np.zeros(n)                                     # nm across the line (toward 067) at the closest pass of Howland
    marks = {}
    dt = 1.0 / 60
    # inbound, before arrival: straight in on 078
    for t in np.arange(17.9, 19.2 + 1e-9, 2 * dt):
        back = np.clip(t_arr - t, 0, None)
        q_ = p0 - (back * g_in)[:, None] * U078
        on = back > 0
        dq = np.hypot(q_[:, 0], q_[:, 1])
        side = np.where(on & (dq < cpa_h), q_[:, 0] * U067[0] + q_[:, 1] * U067[1], side)
        cpa_h = np.where(on, np.minimum(cpa_h, dq), cpa_h)
        cpa_b = np.where(on, np.minimum(cpa_b, np.hypot(q_[:, 0] - BAKER_XY[0], q_[:, 1] - BAKER_XY[1])), cpa_b)
    d1815 = np.hypot(*(p0 - (np.clip(t_arr - T_1815, 0, None) * g_in)[:, None] * U078).T)
    t = 18.75
    end = np.full((n, 2), np.nan)
    s5 = {}
    sl = {}
    while t < 27.0:
        fly = (t >= t_arr) & (t < t_end)
        if P["reversals"]:
            turn = fly & (t >= next_turn)
            direction = np.where(turn, -direction, direction)
            next_turn = np.where(turn, t + rng.gamma(4.0, leg / 4.0), next_turn)
        step = np.where(fly, dt, 0.0)
        pos = pos + (step * (direction * v + w_along))[:, None] * U337 + (step * drift)[:, None] * U067
        dh = np.hypot(pos[:, 0], pos[:, 1])
        db = np.hypot(pos[:, 0] - BAKER_XY[0], pos[:, 1] - BAKER_XY[1])
        side = np.where(fly & (dh < cpa_h), pos[:, 0] * U067[0] + pos[:, 1] * U067[1], side)
        cpa_h = np.where(fly, np.minimum(cpa_h, dh), cpa_h)
        cpa_b = np.where(fly, np.minimum(cpa_b, db), cpa_b)
        for ts in T_S5:
            if ts not in s5 and t >= ts:
                # before arrival the aircraft is still inbound
                back = np.clip(t_arr - ts, 0, None)
                s5[ts] = np.where(back > 0, np.hypot(*(p0 - (back * g_in)[:, None] * U078).T), dh)
        for ts, _ in SLOTS:
            if ts not in sl and t >= ts:
                sl[ts] = (t < t_end, dh.copy())
        done = np.isnan(end[:, 0]) & (t + dt >= t_end)
        end[done] = pos[done]
        t += dt
    w = np.ones(n)
    if P["strength_margin_db"] is not None:
        for ts in T_S5:
            w *= (E(s5[ts]) - E(d1815)) >= P["strength_margin_db"]
    if P["s5_window"] is not None:
        lo_, hi_, which = P["s5_window"]
        for ts in (T_S5 if which == "all" else T_S5[1:2] if which == "1928" else T_S5[-1:]):
            w *= (s5[ts] >= lo_) & (s5[ts] <= hi_)
    for cpa, (p_, r0, r1) in ((cpa_h, P["see"]), (cpa_b, P["see_baker"])):
        if P["glare"] is not None and cpa is cpa_h:
            r1 = np.where(side > 0, P["glare"][0], P["glare"][1])
            r0 = r1 / 3.0
        w *= 1.0 - p_ * np.clip((r1 - cpa) / (r1 - r0), 0, 1)
    if P["silence"] is not None:
        p15, p45, listen, rng_nm = P["silence"]
        for ts, quarter_to in SLOTS:
            up, d_ = sl[ts]
            w *= np.where(up & (d_ <= rng_nm), 1.0 - (p45 if quarter_to else p15) * listen, 1.0)
    margin = P["strength_margin_db"] or 0.0
    radio = np.all([(E(s5[ts]) - E(d1815)) >= margin for ts in T_S5], axis=0)
    return end, w, dict(radio_pass=float(radio.mean()), t_hist=np.histogram(t_end, bins=T_BINS, weights=w)[0] / n)


def run(P, arr, E, seed=1937):
    rng = np.random.default_rng(seed)
    grid = np.zeros((len(Y_EDGES) - 1, len(X_EDGES) - 1))
    diag = {}
    th = np.zeros(len(T_BINS) - 1)
    for s, wt in zip(SCENARIOS, P["scen_weights"]):
        if wt == 0:
            continue
        end, w, d = simulate(arr[s].astype(float), P, rng, E)
        h, _, _ = np.histogram2d(end[:, 1], end[:, 0], bins=[Y_EDGES, X_EDGES], weights=w)
        inside = h.sum() / max(w.sum(), 1e-12)
        grid += wt * h / len(end)                       # keeps each case's own likelihood: cases that fit worse count for less
        th += wt * d["t_hist"]
        diag[s] = dict(share_passing_radio_test=round(d["radio_pass"], 3), mean_weight=round(float(w.mean()), 6), share_inside_map=round(float(inside), 4))
    if P["surface"] is not None:
        p_, a0, a1, hw = P["surface"]
        xc = (X_EDGES[:-1] + X_EDGES[1:]) / 2
        yc = (Y_EDGES[:-1] + Y_EDGES[1:]) / 2
        al, ac = to_line(*np.meshgrid(xc, yc))
        grid = grid * np.where((al >= a0) & (al <= a1) & (np.abs(ac) <= hw), 1.0 - p_, 1.0)
    diag["_end_time_shares"] = [round(float(v), 4) for v in th / th.sum()]
    return grid / grid.sum(), diag


# ------------------------------------------------------------------------------------------- summary
def to_line(x, y):
    return x * U337[0] + y * U337[1], x * U067[0] + y * U067[1]       # along (toward 337), across (toward 067)


def blocks(post, size=10.0):
    """Sum a map into blocks of `size` nm in line coordinates."""
    xc = (X_EDGES[:-1] + X_EDGES[1:]) / 2
    yc = (Y_EDGES[:-1] + Y_EDGES[1:]) / 2
    X, Y = np.meshgrid(xc, yc)
    al, ac = to_line(X, Y)
    ia, ic = np.floor(al / size).astype(int), np.floor(ac / size).astype(int)
    out = {}
    for a_, c_, p_ in zip(ia.ravel(), ic.ravel(), post.ravel()):
        if p_ > 0:
            out[(a_, c_)] = out.get((a_, c_), 0.0) + p_
    return out


def summarise(prior, cov, pd):
    found = prior * cov * pd
    post = prior * (1 - cov * pd)
    p_found = float(found.sum())
    post = post / post.sum()
    xc = (X_EDGES[:-1] + X_EDGES[1:]) / 2
    yc = (Y_EDGES[:-1] + Y_EDGES[1:]) / 2
    X, Y = np.meshgrid(xc, yc)
    al, ac = to_line(X, Y)
    order = np.sort(post.ravel())[::-1]
    area = lambda share: float((np.searchsorted(np.cumsum(order), share) + 1) * CELL ** 2)
    return post, dict(
        prior_share_on_grey=round(float((prior * cov).sum()), 3),
        chance_sonar_would_have_found_it=round(p_found, 3),
        after_sonar_share_still_on_grey=round(float((post * cov).sum()), 3),
        after_sonar_along_nm_p10_p50_p90=[round(float(v)) for v in wq(al, post, (0.1, 0.5, 0.9))],
        after_sonar_across_nm_p10_p50_p90=[round(float(v)) for v in wq(ac, post, (0.1, 0.5, 0.9))],
        after_sonar_share_NNW_of_howland=round(float(post[al > 0].sum()), 3),
        after_sonar_share_east_of_line=round(float(post[ac > 0].sum()), 3),
        after_sonar_share_within_40nm_of_howland=round(float(post[np.hypot(X, Y) < 40].sum()), 3),
        sq_nm_holding_half=round(area(0.5)), sq_nm_holding_90pct=round(area(0.9)))


def regions(post, cov):
    """Share of a map in six plain regions defined by the grey area, in line coordinates."""
    xc = (X_EDGES[:-1] + X_EDGES[1:]) / 2
    yc = (Y_EDGES[:-1] + Y_EDGES[1:]) / 2
    X, Y = np.meshgrid(xc, yc)
    al, ac = to_line(X, Y)
    grey = cov > 0.5
    a_lo, a_hi = float(al[grey].min()), float(al[grey].max())
    band = np.floor(al / 10.0)
    centre = np.zeros_like(al)
    for b in np.unique(band[grey]):
        centre[band == b] = ac[grey & (band == b)].mean()
    beside = (~grey) & (al >= a_lo) & (al <= a_hi)
    r = {
        "on the grey (searched)": grey,
        "beside the grey, east side": beside & (ac > centre),
        "beside the grey, west side": beside & (ac <= centre),
        "beyond its north end, up to 60 nm further": (~grey) & (al > a_hi) & (al <= a_hi + 60),
        "beyond that, further north-north-west": (al > a_hi + 60),
        "beyond its south end (past Baker)": (~grey) & (al < a_lo),
    }
    out = {k: round(float(post[m].sum()), 3) for k, m in r.items()}
    box = (al >= BOX[0]) & (al < BOX[1]) & (np.abs(ac) < BOX[2])
    out["the box 80-120 nm up the line, 20 nm either side (1,600 sq nm)"] = round(float(post[box].sum()), 3)
    areas = {}
    for k, (a0, a1, c0, c1) in AREAS.items():
        m = (~grey) & (al >= a0) & (al < a1) & (ac >= c0) & (ac < c1)
        areas[k] = dict(share=round(float(post[m].sum()), 3), sq_nm=int(m.sum() * CELL ** 2))
        areas[k]["share_per_1000_sq_nm"] = round(areas[k]["share"] / areas[k]["sq_nm"] * 1000, 3)
    out["candidate_areas"] = areas
    return out, dict(grey_along_from_nm=round(a_lo), grey_along_to_nm=round(a_hi))


def wq(v, w, qs):
    i = np.argsort(v.ravel())
    c = np.cumsum(w.ravel()[i])
    return [v.ravel()[i][np.searchsorted(c, q * c[-1])] for q in qs]


def main():
    os.makedirs(O, exist_ok=True)
    arr = arrivals()
    E = field()
    masks = {}
    res = dict(grid_cell_nm=CELL, variants={})
    base_post = base_blocks = None
    rows = []
    cons_blocks, cons_top = {}, {}
    for name, ch in list(VARIANTS.items()) + list(EXTRA.items()):
        P = dict(BASE, **ch)
        key = (P["registration"], P["erode"])
        if key not in masks:
            masks[key] = chart_mask(*key)
        cov, fit = masks[key]
        prior, diag = run(P, arr, E)
        post, s = summarise(prior, cov, P["pd"])
        s["navigation_cases"] = diag
        s["regions_after_sonar"], ext = regions(post, cov)
        b = blocks(post)
        top = sorted(b, key=b.get, reverse=True)[:20]
        if name == "baseline":
            base_post, base_prior, base_blocks, base_top, base_cov = post, prior, b, top, cov
            res["chart"] = dict(fit, **ext)
        s["share_in_baseline_top20_blocks"] = round(float(sum(b.get(k, 0.0) for k in base_top)), 3)
        s["top20_blocks_shared_with_baseline"] = len(set(top) & set(base_top))
        s["end_time_shares"] = diag.pop("_end_time_shares")
        if name == "consolidated":
            cons_maps = (prior, post)
        if name in CONS:
            cons_blocks[name] = b
            cons_top[name] = set(sorted(b, key=b.get, reverse=True)[:20])
        if name in SILENCE:
            s["likelihood"] = float(np.mean([d["mean_weight"] for d in diag.values()]))
            res.setdefault("section_56", {})[name] = s
        elif name in EASTWEST:
            s["likelihood_not_seen_and_radio"] = float(np.mean([d["mean_weight"] for k_, d in diag.items() if not k_.startswith("_")]))
            res.setdefault("section_55", {})[name] = s
        elif name in EXTRA:
            res.setdefault("section_54", {})[name] = s
        else:
            res["variants"][name] = s
            rows.append((name, set(top)))
        print("%-58s found-by-sonar %.2f | after: along %s across %s | NNW %.2f east %.2f | half in %d sq nm | top20 shared %d" % (
            name[:58], s["chance_sonar_would_have_found_it"], s["after_sonar_along_nm_p10_p50_p90"], s["after_sonar_across_nm_p10_p50_p90"],
            s["after_sonar_share_NNW_of_howland"], s["after_sonar_share_east_of_line"], s["sq_nm_holding_half"], s["top20_blocks_shared_with_baseline"]))
    # blocks of the baseline, and in how many variants each is in the top 20
    cb = blocks(base_cov * (base_post > -1))      # grey fraction summed per block (cells), turned into a share below
    nb = blocks(np.ones_like(base_post))
    out_rows = []
    for k in sorted(base_blocks, key=base_blocks.get, reverse=True)[:40]:
        a0, c0 = k[0] * 10.0, k[1] * 10.0
        cx, cy = (a0 + 5) * U337 + (c0 + 5) * U067
        out_rows.append(dict(along_from=a0, along_to=a0 + 10, across_from=c0, across_to=c0 + 10,
                             lat=round(HOWLAND[0] + cy / NM_PER_DEG, 3), lon=round(HOWLAND[1] + cx / (NM_PER_DEG * np.cos(np.radians(HOWLAND[0]))), 3),
                             share=round(base_blocks[k], 4), grey_fraction=round(cb.get(k, 0.0) / nb[k], 2),
                             in_top20_of_variants=sum(k in t for _, t in rows)))
    import csv
    with open(os.path.join(O, "where_blocks.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0]))
        w.writeheader()
        w.writerows(out_rows)
    cbk = cons_blocks["consolidated"]
    turn_c = [n for n in CONS if "one way" not in n]
    crow, cum = [], 0.0
    for k in sorted(cbk, key=cbk.get, reverse=True)[:40]:
        a0, c0 = k[0] * 10.0, k[1] * 10.0
        cx, cy = (a0 + 5) * U337 + (c0 + 5) * U067
        cum += cbk[k]
        crow.append(dict(along_from=a0, along_to=a0 + 10, across_from=c0, across_to=c0 + 10,
                         lat=round(HOWLAND[0] + cy / NM_PER_DEG, 3), lon=round(HOWLAND[1] + cx / (NM_PER_DEG * np.cos(np.radians(HOWLAND[0]))), 3),
                         share=round(cbk[k], 4), cumulative=round(cum, 3), grey_fraction=round(cb.get(k, 0.0) / nb[k], 2),
                         in_top20_of_turning_variants=sum(k in cons_top[n] for n in turn_c), of=len(turn_c)))
    with open(os.path.join(O, "where_consolidated.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(crow[0]))
        w.writeheader()
        w.writerows(crow)
    print("\nconsolidated map, top blocks (10 nm squares): along, across, lat, lon, share, cumulative, grey, in top 20 of %d turning variants" % len(turn_c))
    for r in crow[:16]:
        print("  %5d %5d  %6.3f %8.3f  %.4f %.3f  %.2f  %d" % (r["along_from"], r["across_from"], r["lat"], r["lon"], r["share"], r["cumulative"], r["grey_fraction"], r["in_top20_of_turning_variants"]))
    turning = [n for n in res["variants"] if not n.startswith("one way")]
    res["regions_after_sonar_baseline_min_max"] = {
        k: [res["variants"]["baseline"]["regions_after_sonar"][k]] + [f([res["variants"][n]["regions_after_sonar"][k] for n in turning]) for f in (min, max)]
        for k in res["variants"]["baseline"]["regions_after_sonar"] if k != "candidate_areas"}
    res["chance_sonar_would_have_found_it_min_max"] = [f([res["variants"][n]["chance_sonar_would_have_found_it"] for n in turning]) for f in (min, max)]
    res["sq_nm_holding_half_min_max"] = [f([res["variants"][n]["sq_nm_holding_half"] for n in turning]) for f in (min, max)]
    for k, v in res["regions_after_sonar_baseline_min_max"].items():
        print("%-45s baseline %.3f  range %.3f-%.3f" % (k, *v))
    print("baseline candidate areas:", res["variants"]["baseline"]["regions_after_sonar"]["candidate_areas"])
    print("found by sonar, range over variants with turning:", res["chance_sonar_would_have_found_it_min_max"], "| half-area:", res["sq_nm_holding_half_min_max"])
    res["variants_run"] = len(rows)
    res["baseline_top_blocks"] = out_rows[:15]
    res["blocks_in_top20_of_every_variant"] = [r for r in out_rows if r["in_top20_of_variants"] == len(rows)]
    res["blocks_in_top20_of_at_least_80pct"] = sum(r["in_top20_of_variants"] >= 0.8 * len(rows) for r in out_rows)
    print()
    for n, v in res["section_54"].items():
        print(n)
        print("   found by sonar %.2f | half in %d sq nm | along %s | %s" % (
            v["chance_sonar_would_have_found_it"], v["sq_nm_holding_half"], v["after_sonar_along_nm_p10_p50_p90"],
            ", ".join("%s %.2f" % (k.split(",")[0].split("(")[0].strip()[:26], x) for k, x in v["regions_after_sonar"].items() if k != "candidate_areas")))
        print("   " + " | ".join("%s: %.3f in %d sq nm (%.3f per 1000)" % (k.split("(")[0].strip(), a["share"], a["sq_nm"], a["share_per_1000_sq_nm"]) for k, a in v["regions_after_sonar"]["candidate_areas"].items()))
    print("\nend of flight, shares: before 2045 | 2045-2115 | 2115-2145 | 2145-2215 | 2215-2315 | later")
    for n, v in res["section_56"].items():
        ca = v["regions_after_sonar"]["candidate_areas"]
        rg = v["regions_after_sonar"]
        print("%-46s %s | sonar %.2f | half in %5d | along %s | N/E/S %s | far NNW %.2f past Baker %.2f" % (
            n, " ".join("%.2f" % x for x in v["end_time_shares"]), v["chance_sonar_would_have_found_it"], v["sq_nm_holding_half"],
            v["after_sonar_along_nm_p10_p50_p90"], " ".join("%.2f" % a["share"] for a in ca.values()),
            rg["beyond that, further north-north-west"], rg["beyond its south end (past Baker)"]))
    print()
    for gn in ("sun glare", "no glare"):
        ref = res["section_55"]["close reading, %s, line +0 nm" % gn]
        for n, v in res["section_55"].items():
            if gn not in n:
                continue
            v["sonar_miss"] = round(1 - v["chance_sonar_would_have_found_it"], 3)
            v["relative_likelihood_island_not_seen"] = round(v["likelihood_not_seen_and_radio"] / ref["likelihood_not_seen_and_radio"], 2)
            v["relative_likelihood_with_sonar_null"] = round(v["likelihood_not_seen_and_radio"] * v["sonar_miss"] / (ref["likelihood_not_seen_and_radio"] * (1 - ref["chance_sonar_would_have_found_it"])), 2)
            ca = v["regions_after_sonar"]["candidate_areas"]
            print("%-40s not-seen x%.2f | with sonar null x%.2f | sonar chance %.2f | half in %d | N/E/S %s | west of grey %.2f" % (
                n, v["relative_likelihood_island_not_seen"], v["relative_likelihood_with_sonar_null"], v["chance_sonar_would_have_found_it"],
                v["sq_nm_holding_half"], " ".join("%.2f" % a["share"] for a in ca.values()), v["regions_after_sonar"]["beside the grey, west side"]))
    json.dump(res, open(os.path.join(O, "where.json"), "w"), indent=1)
    figure(base_prior, base_post, base_cov, out_rows)
    figure(cons_maps[0], cons_maps[1], base_cov, out_rows, name="where_consolidated.png",
           titles=("consolidated, before the sonar searches", "consolidated, after them"), boxes=True)


def figure(prior, post, cov, rows, name="where_map.png", titles=("before the sonar searches", "after them (baseline)"), boxes=False):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12, 8), sharey=True)
    ext = [X_EDGES[0], X_EDGES[-1], Y_EDGES[0], Y_EDGES[-1]]
    for ax, m, title in ((axes[0], prior, titles[0]), (axes[1], post, titles[1])):
        ax.imshow(np.ma.masked_less(m, m.max() * 0.01), origin="lower", extent=ext, cmap="viridis", interpolation="nearest")
        ax.contour((X_EDGES[:-1] + X_EDGES[1:]) / 2, (Y_EDGES[:-1] + Y_EDGES[1:]) / 2, cov, levels=[0.5], colors="0.35", linewidths=0.8)
        ax.plot([-250 * U337[0], 290 * U337[0]], [-250 * U337[1], 290 * U337[1]], color="k", lw=0.5, ls=":")
        ax.plot(0, 0, "r^", ms=6)
        ax.annotate("Howland", (0, 0), xytext=(6, -2), textcoords="offset points", fontsize=8)
        ax.plot(*BAKER_XY, "r^", ms=5)
        ax.annotate("Baker", BAKER_XY, xytext=(6, -2), textcoords="offset points", fontsize=8)
        if boxes:
            for (a0, a1, c0, c1), lab in zip(AREAS.values(), ("north box", "east strip", "south box")):
                pts = np.array([a * U337 + c * U067 for a, c in ((a0, c0), (a1, c0), (a1, c1), (a0, c1), (a0, c0))])
                ax.plot(pts[:, 0], pts[:, 1], color="tab:red", lw=0.9)
                ax.annotate(lab, pts[1], xytext=(3, 3), textcoords="offset points", fontsize=7, color="tab:red")
        ax.set_xlim(-120, 120)
        ax.set_ylim(-200, 240)
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("nm east of Howland")
    axes[0].set_ylabel("nm north of Howland")
    fig.suptitle("Where the model puts the aircraft if it came down at sea near Howland\n"
                 "grey outline: sonar mosaic of the published Nauticos/Waitt chart; dotted: the 157/337 line", fontsize=10)
    plt.tight_layout()
    plt.savefig(os.path.join(O, name), dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    main()
