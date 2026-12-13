#!/usr/bin/env python3
"""Measured space weather for the flight and the week of reported signals: the planetary geomagnetic index Kp
(GFZ Potsdam, three-hourly since 1932) and the daily sunspot number (SILSO, Royal Observatory of Belgium).
A geomagnetic storm or an unusually disturbed day would be a physical reason for poor high-frequency radio.
Writes out/spaceweather.json"""
import os, json
import numpy as np, pandas as pd, requests

H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "data"); O = os.path.join(H, "out")
SRC = {"kp.txt": "https://kp.gfz-potsdam.de/app/files/Kp_ap_since_1932.txt", "sn.csv": "https://www.sidc.be/SILSO/INFO/sndtotcsv.php"}

def main():
    os.makedirs(D, exist_ok=True)
    for f, u in SRC.items():
        p = os.path.join(D, f)
        if not os.path.exists(p): r = requests.get(u, headers={"User-Agent": "research-script/1.0"}, timeout=120); r.raise_for_status(); open(p, "wb").write(r.content)
    kp = pd.read_csv(os.path.join(D, "kp.txt"), comment="#", sep=r"\s+", header=None, names=["y", "m", "d", "h", "hm", "days", "days_m", "kp", "ap", "def"])
    kp["t"] = pd.to_datetime(dict(year=kp.y, month=kp.m, day=kp.d)) + pd.to_timedelta(kp.h, unit="h"); kp = kp[kp.kp >= 0].set_index("t")
    sn = pd.read_csv(os.path.join(D, "sn.csv"), sep=";", header=None, usecols=[0, 1, 2, 4], names=["y", "m", "d", "sn"]); sn["t"] = pd.to_datetime(dict(year=sn.y, month=sn.m, day=sn.d)); sn = sn[sn.sn >= 0].set_index("t").sn
    daily = kp.ap.resample("1D").mean(); y37 = daily["1937"]; out = dict(days=[])
    for d in pd.date_range("1937-07-01", "1937-07-10"):
        k = kp.loc[str(d.date())]; out["days"].append(dict(date=str(d.date()), kp_3h=[round(float(x), 2) for x in k.kp], kp_max=round(float(k.kp.max()), 2), ap_mean=round(float(k.ap.mean()), 1),
                                                           share_of_1937_days_quieter=round(float((y37 < k.ap.mean()).mean()), 3), sunspot_number=int(sn[d])))
    fl = kp.loc["1937-07-02 00:00":"1937-07-02 21:00"]; out["flight_2_july_0000_to_2100_gmt"] = dict(kp_max=round(float(fl.kp.max()), 2), kp_values=[round(float(x), 2) for x in fl.kp])
    out["first_interval_with_kp_5_or_more_after_2_july"] = str(kp[(kp.index >= "1937-07-02") & (kp.kp >= 5)].index[0]); out["median_daily_ap_1937"] = round(float(y37.median()), 1)
    out["sunspot_number_1937_mean"] = round(float(sn["1937"].mean()), 1); out["share_of_1937_days_with_fewer_sunspots_than_2_july"] = round(float((sn["1937"] < sn["1937-07-02"]).mean()), 3)
    for d in out["days"]: print(d)
    print({k: v for k, v in out.items() if k != "days"}); json.dump(out, open(os.path.join(O, "spaceweather.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
