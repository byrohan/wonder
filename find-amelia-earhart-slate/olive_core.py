"""Adapted from Olive R284 where.py, commit c6f26e03a651b07cfdaae32c786a917f01099bee.
The random number stream and minute stepping through flight, radio and
island filters are retained. Slot weighting and map assembly are external.
"""
import numpy as np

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
    silence=None)
SLOTS = ((20.75, 1), (21.25, 0), (21.75, 1), (22.25, 0), (22.75, 1), (23.25, 0))     # GMT hours; 1 marks a quarter-to slot
T_BINS = np.array([20.22, 20.75, 21.25, 21.75, 22.25, 23.25, 27.01])
OPTIONS=dict(BASE, soon_share=0., s5_window=(0.,87.,"all"), glare=(20.,8.), across_sd=18.)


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
        for ts in (T_S5 if which == "all" else T_S5[-1:]):
            w *= (s5[ts] >= lo_) & (s5[ts] <= hi_)
    for cpa, (p_, r0, r1) in ((cpa_h, P["see"]), (cpa_b, P["see_baker"])):
        if P["glare"] is not None and cpa is cpa_h:
            r1 = np.where(side > 0, P["glare"][0], P["glare"][1])
            r0 = r1 / 3.0
        w *= 1.0 - p_ * np.clip((r1 - cpa) / (r1 - r0), 0, 1)
    # Extension: keep positive original weights before silence, actual end
    # times, signed side, position and slot status from this same replay.
    count=np.sum([on for on,_ in sl.values()],axis=0)
    return end,w,t_end,count,across
