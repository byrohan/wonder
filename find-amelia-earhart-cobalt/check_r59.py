#!/usr/bin/env python3
"""Own re-run of R59 (Butter): the telegram's '8.30 Sydney time July second' in GMT and in the civil times
of Auckland and Nauru, from the IANA time-zone database shipped with Python/the system (zoneinfo)."""
from datetime import datetime, timezone, timedelta
from zoneinfo import ZoneInfo
import importlib.metadata as md

t = datetime(1937, 7, 2, 20, 30, tzinfo=ZoneInfo("Australia/Sydney")); u = t.astimezone(timezone.utc)
print("2030 Sydney 2 July 1937 =", u.strftime("%H%M GMT %d %b"), "| Sydney offset", t.utcoffset())
for z in ("Pacific/Auckland", "Pacific/Nauru"):
    x = u.astimezone(ZoneInfo(z)); print(z, x.strftime("%H%M %d %b"), "offset", x.utcoffset())
for off in (11.0, 10.5): print("ship's clock at +%.1f h: %s" % (off, (u + timedelta(hours=off)).strftime("%H%M")), "-> a 2200 recollection is", (datetime(1937, 7, 2, 22, 0) - timedelta(hours=off)).strftime("%H%M GMT"))
try: print("tzdata package", md.version("tzdata"))
except Exception: print("tzdata: system database")
