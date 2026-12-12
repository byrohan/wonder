"""A simple physics fuel model for the Boeing 777-200ER, used only as a soft constraint.

Drag from a parabolic polar with a compressibility term, thrust-specific fuel consumption scaled with
temperature and Mach.  One constant is calibrated on MH370's own flight plan (trip fuel 37,200 kg for
5 h 34 min, i.e. about 6,650 kg/h at ~205 t, FL350, Mach 0.83, ISA+10).  Expect errors of several per cent:
the model is used with a wide tolerance and the results are reported with and without it.

Known facts used: fuel on board 43,800 kg at 17:06:43 UTC (last ACARS report), zero-fuel weight 174,369 kg,
second engine flame-out about 00:17:30 UTC (two minutes before the 00:19:29 log-on request).
"""
import math

import numpy as np

S_WING, G0 = 427.8, 9.80665
CD0, K_IND = 0.0145, 0.0450
ZFW, FUEL_1707 = 174369.0, 43800.0
T_1707, T_EXHAUST = 17 * 3600 + 7 * 60, 86400 + 17 * 60 + 30


def isa_p_pa(fl):
    h = fl * 100 * 0.3048
    return 101325 * (1 - 2.25577e-5 * h) ** 5.25588 if h <= 11000 else 22632.1 * math.exp(-(h - 11000) / 6341.62)


def drag_n(mass, fl, mach):
    q = 0.7 * isa_p_pa(fl) * mach**2
    cl = mass * G0 / (q * S_WING)
    mdd = 0.87 - 0.14 * (cl - 0.45)
    mcr = mdd - 0.108
    wave = 20.0 * max(mach - mcr, 0.0) ** 4
    return q * S_WING * (CD0 + K_IND * cl**2 + wave), cl


_CT = None


def fuel_flow(mass, fl, mach, temp_k):
    """kg per hour, both engines."""
    global _CT
    if _CT is None:
        _CT = 1.0
        _CT = 6650.0 / fuel_flow(205000.0, 350, 0.83, 228.7)
    d, _ = drag_n(mass, fl, mach)
    tsfc = 1.6e-5 * math.sqrt(temp_k / 216.65) * (1 + 0.45 * (mach - 0.83))
    return _CT * tsfc * d * 3600.0


def burn(mass_fuel0, t0, t1, fl, mach_of_t, temp_of_t, dt=300.0):
    """Fuel left (kg) after flying from t0 to t1 (seconds) at a flight level."""
    fuel, t = mass_fuel0, t0
    while t < t1 - 1e-6:
        h = min(dt, t1 - t)
        ff = fuel_flow(ZFW + max(fuel, 0.0), fl, mach_of_t(t + h / 2), temp_of_t(t + h / 2))
        fuel -= ff * h / 3600.0
        t += h
    return fuel


def margin(route, temps_at_arcs, t_arcs):
    """Fuel left at 00:17:30 (kg; negative = would have run dry earlier) for a fitted route."""
    fl, m0, dm = route["fl"], route["mach0"], route["dmach"]
    t2 = t_arcs[0]
    f = burn(FUEL_1707, T_1707, 17 * 3600 + 21 * 60, 350, lambda t: 0.82, lambda t: 228.7)
    f = burn(f, 17 * 3600 + 21 * 60, 18 * 3600 + 28 * 60, 340, lambda t: 0.86, lambda t: 230.8)
    mach = lambda t: m0 + dm * (max(t, t2) - t2) / 3600.0
    temp = lambda t: float(np.interp(t, t_arcs, temps_at_arcs))
    return burn(f, 18 * 3600 + 28 * 60, T_EXHAUST, fl, mach, temp)


if __name__ == "__main__":
    print("fuel flow kg/h (ISA+10 below FL360):")
    for m, fl, mach in [(218e3, 350, 0.82), (205e3, 350, 0.83), (190e3, 350, 0.83), (200e3, 400, 0.84), (200e3, 400, 0.87),
                        (200e3, 300, 0.82), (200e3, 250, 0.80), (200e3, 200, 0.775), (200e3, 350, 0.70), (200e3, 250, 0.60)]:
        d, cl = drag_n(m, fl, mach)
        print(f"  {m/1e3:.0f} t FL{fl} M{mach:.3f}: {fuel_flow(m, fl, mach, 228.7):6.0f}   L/D {m*G0/d:.1f}  CL {cl:.2f}")
