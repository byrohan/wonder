"""Geocentric tropical ephemeris of 2026 ED138 from JPL Horizons (quantity 31:
observer ecliptic longitude/latitude of date), 10-day steps START..STOP.
Prints every sign ingress (direct, or back by retrograde motion), and writes out/ed138_ephemeris.csv.
Usage: ed138_ephemeris.py [START=1900-01-01] [STOP=2200-01-01]"""
import os, sys, urllib.parse, urllib.request
import nbody

HERE = os.path.dirname(os.path.abspath(__file__))
START = sys.argv[1] if len(sys.argv) > 1 else "1900-01-01"
STOP = sys.argv[2] if len(sys.argv) > 2 else "2200-01-01"
SIGNS = ["Aries", "Taurus", "Gemini", "Cancer", "Leo", "Virgo", "Libra", "Scorpio", "Sagittarius",
         "Capricorn", "Aquarius", "Pisces"]
cache = os.path.join(HERE, "data", f"ed138_geo_{START}_{STOP}.txt")
if not os.path.exists(cache):
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    q = {"format": "text", "COMMAND": "'DES=2026 ED138;'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES",
         "EPHEM_TYPE": "OBSERVER", "CENTER": "'500@399'", "START_TIME": f"'{START}'", "STOP_TIME": f"'{STOP}'",
         "STEP_SIZE": "'10 d'", "QUANTITIES": "'31'", "CSV_FORMAT": "YES"}
    open(cache, "w").write(urllib.request.urlopen("https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q),
                                                  context=nbody.ctx(), timeout=180).read().decode())
t = open(cache).read()
rows = []
for line in t[t.index("$$SOE") + 5:t.index("$$EOE")].strip().splitlines():
    p = [x.strip() for x in line.split(",")]
    rows.append((p[0], float(p[-3]), float(p[-2])))
with open(os.path.join(HERE, "out", "ed138_ephemeris.csv"), "w") as fh:
    fh.write("date,ecl_lon_of_date_deg,ecl_lat_deg\n")
    for r in rows:
        fh.write("%s,%.4f,%.4f\n" % r)
ing = []
for (d0, l0, _), (d1, l1, _) in zip(rows, rows[1:]):
    s0, s1 = int(l0 // 30), int(l1 // 30)
    if s0 != s1:
        ing.append((d1, SIGNS[s1], "direct" if (s1 - s0) % 12 == 1 else "retrograde"))
for d, s, how in ing:
    print(f"{d}  enters {s:11s} ({how})")
