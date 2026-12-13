#!/bin/bash
# Reproduce everything from a fresh clone.  Needs python3 (3.10+) and internet.  ~60 MB of public data.
set -e
cd "$(dirname "$0")"
python3 -m venv .venv
.venv/bin/pip install -q -r requirements.txt
.venv/bin/python fetch_icoads.py     # ICOADS R3.1 ship reports, June+July 1937 (NOAA NCEI, 24 MB)
.venv/bin/python fetch_20cr.py       # 20CRv3 wind subset (NOAA PSL OPeNDAP; the server can take 10-15 min)
.venv/bin/python winds.py            # winds along the route, required airspeed per leg
.venv/bin/python ships.py            # reanalysis vs ship winds; the Nauru-bound ship at 1030 GMT
.venv/bin/python celestial.py        # sun line, sunrise, Moon cut
.venv/bin/python flight.py           # airspeed / fuel Monte Carlo, Gardner reach
.venv/bin/python ships_wide.py       # the Nauru ship's whole voyage; ships near Howland and Gardner in July
.venv/bin/python fetch_20cr_v2.py    # older reanalysis version, for the cross-check
.venv/bin/python winds_crosscheck.py
.venv/bin/python sighting.py         # fuel consequences of each candidate ship
.venv/bin/python sighting_forward.py # steady-airspeed forward test of the 1030 GMT sighting
.venv/bin/python lateral.py          # 2-D dead reckoning: which side of Howland; sighting geometry
.venv/bin/python visibility.py       # darkness, logged cloud/visibility, light ranges
.venv/bin/python sighting2d.py       # 2-D sighting test with a night-visibility gate
.venv/bin/python endgame.py          # fuel and end point for each reading of the sighting
.venv/bin/python telegram.py         # Sydney telegram vs logbook; track by way of Nauru (downloads 2 PDFs from tighar.org, ~4 min)
.venv/bin/python check_r30.py        # re-run of R30 (alternative forecast), also on the Nauru track
.venv/bin/python telegram_sens.py    # stress tests of the Nauru-track result (about 7 min)
.venv/bin/python check_r31.py        # re-run of R31 (Ontario bridge-log weather; downloads WEATHER.PDF from tighar.org)
.venv/bin/python bridge_logs.py      # Ontario and Itasca hourly bridge-log winds against 20CRv3
.venv/bin/python best_evidence.py    # corrected wind and the crew's own wind report (about 5 min)
.venv/bin/python speedup.py          # airspeed allowed to change after 1030 GMT (about 3 min)
.venv/bin/python speedup_fuel.py     # fuel for each reading when the airspeed may change (about 2 min)
.venv/bin/python check_r50.py        # own re-run of R50 (time split of the wind bias)
.venv/bin/python check_r46.py        # re-run of R46 (which forecast flips the ship)
.venv/bin/python check_r42.py        # own-code re-run of R42 and R43 (sun azimuth)
.venv/bin/python myrtlebank.py       # logbook voyage against newspaper notices for the Myrtlebank
.venv/bin/python check_r41.py        # re-run of R41
.venv/bin/python check_r49.py        # re-run of R49
.venv/bin/python check_r54.py        # the logbook ship's own course and speed (R54)
.venv/bin/python steamer_pos.py      # sighting shares with the corrected steamer position (about 3 min)
STEAMER_POS=r54 .venv/bin/python speedup.py && STEAMER_POS=r54 .venv/bin/python speedup_fuel.py   # item 15 with the corrected steamer position
.venv/bin/python check_r61.py        # own-code re-run of R61
.venv/bin/python check_r34.py        # re-run of R34
.venv/bin/python steamer_aims.py     # which track south of Nauru fits the corrected steamer position (about 2 min)
STEAMER_POS=r54 .venv/bin/python sighting2d.py   # item 11 with the corrected steamer position
.venv/bin/python check_r59.py        # own re-run of R59
.venv/bin/python flip60.py           # believed wind and wind correction on the 60 nm track (about 3 min)
.venv/bin/python check_r64.py        # re-run of R64
.venv/bin/python check_r52.py        # own-code re-run of R52
.venv/bin/python sighting_map.py     # map of the tracks, ships and Nauru
.venv/bin/python check_r37.py        # own-code re-run of R37
.venv/bin/python check_r28.py        # own-code re-run of R28
.venv/bin/python check_r22.py        # own-code re-run of R22
.venv/bin/python check_bearings.py   # own-code re-run of Vermilion R9 and R3
.venv/bin/python check_more.py       # own-code re-run of Vermilion R13, R14, R17, R21
echo "done - see out/*.json and out/*.png"
