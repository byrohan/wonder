#!/usr/bin/env python3
"""Own-code re-run of R28 (Sky): the Nauru pilot-balloon winds of 0800 local 2 July 1937
(from 090 at 14, 12, 24 mph at 2,000 / 4,000 / 7,500 ft, Chater report p.7) against 20CRv3.
Uses the files fetched by fetch_20cr.py and the sampler in winds.py (linear in time, log-pressure,
latitude, longitude), not R28's own interpolation. Also gives the ensemble spread, which R28 does not."""
import numpy as np
import winds
from common import *

NAURU = (-(32/60), 166 + 55/60); OBS = {2000: 14, 4000: 12, 7500: 24}      # mph, all from 090
for label, h in (("2030 UTC 1 July (0800 at +11:30)", -3.5), ("2130 UTC 1 July", -2.5)):
    print(label)
    for ft, mph in OBS.items():
        p = float(ft_to_hpa(ft)); a = lambda da: float(winds.sample(da, [h], [NAURU[0]], [NAURU[1]], [p])[0]) * MS_TO_KT
        u, v, su, sv = a(winds.U), a(winds.V), a(winds.SU), a(winds.SV)
        d, s = wind_from(u, v); ou = -mph * 0.868976                         # observed: from due east
        print("  %4d ft %.2f hPa: model from %.1f deg at %.2f kt | model minus observed: east %+.2f north %+.2f kt, vector %.2f kt | ensemble spread u %.1f v %.1f kt"
              % (ft, p, d, s, u - ou, v, np.hypot(u - ou, v), su, sv))
