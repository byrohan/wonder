"""Contrail physics on ERA5: could a Boeing 777 have left a contrail, and would it have lasted?

Schmidt-Appleman criterion (Schumann 1996) for formation, ice supersaturation for persistence.
"""
import math
from pathlib import Path

import numpy as np
import xarray as xr

HERE = Path(__file__).resolve().parent
EI_H2O, CP, EPS, Q_FUEL, ETA = 1.25, 1004.0, 0.622, 43.2e6, 0.33      # Trent 892 cruise efficiency ~0.33


def e_ice(T):
    return np.exp(9.550426 - 5723.265 / T + 3.53068 * np.log(T) - 0.00728332 * T)


def e_liq(T):
    return np.exp(54.842763 - 6763.22 / T - 4.210 * np.log(T) + 0.000367 * T
                  + np.tanh(0.0415 * (T - 218.8)) * (53.878 - 1331.22 / T - 9.44523 * np.log(T) + 0.014025 * T))


def vapour_pressure(q, p_pa):
    return q * p_pa / (EPS + (1 - EPS) * q)


def rhi(T, q, p_hpa):
    return vapour_pressure(q, p_hpa * 100.0) / e_ice(T)


def sac_threshold(T, q, p_hpa, eta=ETA):
    """Returns (forms, margin_K): contrail forms when the mixing line touches liquid saturation.
    margin_K = critical temperature minus ambient temperature (positive = forms)."""
    p = p_hpa * 100.0
    G = EI_H2O * CP * p / (EPS * Q_FUEL * (1 - eta))
    x = np.log(G - 0.053)
    t_lm = 273.15 - 46.46 + 9.43 * x + 0.72 * x**2
    e_amb = vapour_pressure(q, p)
    # critical temperature: the tangent mixing line through (T_c, e_amb) touches e_liq at T_LM
    t_c = t_lm - (e_liq(t_lm) - e_amb) / G
    return T < t_c, t_c - T


class Fields:
    def __init__(self):
        ds = xr.open_dataset(HERE / "data" / "era5" / "era5_pl.nc")
        self.ds = ds
        self.lev = ds.level.values.astype(float)
        self.t = ((ds.time.values - np.datetime64("2014-03-07T00:00")) / np.timedelta64(1, "s")).astype(float)

    def at(self, tsec, p_hpa, lat, lon):
        """T (K), q, u, v (m/s), cloud ice, cloud fraction interpolated to a point."""
        d = self.ds.interp(time=np.datetime64("2014-03-07T00:00") + np.timedelta64(int(tsec), "s"),
                           latitude=lat, longitude=lon)
        lp = np.log(self.lev)
        out = {}
        for k, name in (("T", "temperature"), ("q", "specific_humidity"), ("u", "u_component_of_wind"),
                        ("v", "v_component_of_wind"), ("ciwc", "specific_cloud_ice_water_content"),
                        ("cc", "fraction_of_cloud_cover"), ("z", "geopotential")):
            out[k] = float(np.interp(math.log(p_hpa), lp, d[name].values))
        return out


if __name__ == "__main__":
    import paths
    F = Fields()
    print("Known radar leg (Malacca Strait, 18:00-18:22 UTC) and candidate levels:")
    for name, la, lo, tm in (("VAMPI 18:13", 6.18, 97.59, "18:13:00"), ("last radar 18:22", 6.58, 96.34, "18:22:12"),
                             ("NILAM 18:26", 6.75, 95.98, "18:26:00"), ("5N 94.5E 18:55", 5.0, 94.5, "18:55:00"),
                             ("2N 94E 19:20", 2.0, 94.0, "19:20:00")):
        row = []
        for fl in (300, 340, 350, 370, 390, 410):
            p = paths.isa_pressure_hpa(fl)
            a = F.at(paths.sat.hms(tm), p, la, lo)
            forms, margin = sac_threshold(a["T"], a["q"], p)
            row.append(f"FL{fl}: T {a['T']-273.15:5.1f}C RHi {100*rhi(a['T'], a['q'], p):3.0f}% SAC {margin:+5.1f}K")
        print(f"  {name:<18}", " | ".join(row))
