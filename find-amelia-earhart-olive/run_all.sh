#!/bin/bash
# Rebuilds every number in the README. Needs Python 3.10+ and: pip install -r requirements.txt
# Downloads public data into data/ (about 80 MB): UHSLC tide gauges, NASA GOT4.10c, TIGHAR's catalog and tide table.
set -e
cd "$(dirname "$0")"
python3 catalog.py
python3 tide.py
python3 gardner_tide.py
python3 validate_tide.py
python3 signals_tide.py
python3 tighar_compare.py
python3 marshalls.py
python3 reef_fetch.py   # about 3 minutes, 300 small windowed reads from AWS Open Data
python3 reef.py
python3 reef_1937.py
python3 reef_sensitivity.py
python3 wet_or_dry.py
python3 tide_from_orbit.py
python3 atoll_fetch.py  # about 2 minutes
python3 atoll.py
python3 high_ground.py
python3 spaceweather.py
python3 reef_swir.py
python3 windows_1937.py
python3 overflight.py
python3 daybyday.py
python3 sealevel_1937.py
python3 seabed.py
python3 decoys.py       # about 3 minutes, 301 reduced-resolution reads
python3 msg281.py
python3 water_messages.py
python3 catalog_probability.py
python3 calls_and_answers.py
python3 core_set.py
python3 bearings_itasca.py   # fetches the Itasca's track (34 kB) from tighar.org
python3 stations.py          # reads the same track
python3 bearings_tide.py
python3 figure.py
python3 moments.py
python3 beach.py
python3 surf.py
python3 cloud_guard.py
python3 refit_guarded.py
python3 moat.py
python3 crossing.py
python3 daylight.py
python3 shadow.py
python3 behind_beach.py
python3 survey_1938.py
python3 photos_1938.py
python3 high_waters.py
python3 beach_hires.py
python3 photo_1937.py   # needs data/s2_atoll.npz from atoll_fetch.py; about 8 minutes
python3 mckean.py
# python3 reach.py     # same requirement as arrival.py
# python3 arrival_sensitivity.py
# python3 strength.py
# python3 strength_gain.py
# python3 engine_hours.py   # after core_set.py
# python3 noseover.py   # after strength.py
# python3 smoke.py
# python3 arrival.py   # needs the neighbouring find-amelia-earhart-cobalt folder and its data
python3 bones.py             # fetches two public skeleton files (1.3 MB) from the Internet Archive
python3 echo281.py           # fetches two 1937 message files (0.8 MB) from tighar.org
python3 seastate.py          # fetches the ships' weather table (0.2 MB) from tighar.org
python3 lee.py               # reads the whole-atoll image stack made by atoll_fetch.py
python3 calls281.py          # fetches the radio logs (0.5 MB) and the ships' table from tighar.org
python3 press_reef.py        # reads 59 newspaper pages from loc.gov, a few seconds apart (about 15 minutes)
python3 who_heard_words.py
python3 template281.py
python3 carrier_nights.py
python3 where.py             # fetches the Nauticos chart (0.8 MB); about 90 seconds
python3 skywave_trend.py
python3 seabed_where.py  # fetches 5 MB of ETOPO 2022
python3 silence.py
python3 gardner_6210.py  # about a minute
python3 waitt_fetch.py grd   # 100 sonar grids from MGDS, 0.45 GB, a few minutes
python3 waitt_cover.py
python3 waitt_lines.py       # fetches the raw files' listing (13 MB)
python3 waitt_fetch.py tif   # 100 sonar images from MGDS, 8.7 GB, about half an hour
python3 waitt_scan.py        # about two hours on one core; "waitt_scan.py part i/n" lets n copies share it, then run it once more without
python3 waitt_hide.py plant  # about an hour and a half on one core; "plant i/n" lets n copies share it
python3 waitt_hide.py
python3 where_pooled.py      # about four minutes
python3 waitt_relook.py
python3 waitt_contacts.py 743 south   # the 320 strongest and every other candidate south of 0.68N: about 33 GB of raw files in turn, two hours on one core; "waitt_contacts.py 743 i/n south" lets n copies share it
python3 waitt_clutter.py fetch   # 72 raw files, about 2 GB in all, fetched one at a time and deleted once read; 15 minutes
python3 waitt_clutter.py
python3 waitt_relooks.py fetch   # 98 raw files, 12.6 GB in all, fetched and deleted in turn; 25 minutes with "fetch i/3" three times
python3 waitt_relooks.py
python3 where_other.py
python3 waitt_plant.py fetch   # 38 more raw files, about 1 GB, fetched and deleted in turn; 10 minutes
python3 waitt_plant.py
python3 where_final.py
python3 waitt_site.py   # 14 raw files, 0.3 GB
python3 ledger.py
python3 dateline.py
python3 ships.py scan && python3 ships.py chips && python3 ships.py   # about 40 GB read over HTTP, two to four hours
python3 ships.py control
python3 ships.py plant && python3 ships.py
python3 nightlights.py fetch && python3 nightlights.py   # 513 small images, 0.9 GB kept in data/dnb
python3 where_seen.py
python3 chart_fit.py && python3 where_final.py outline && python3 where_seen.py outline
python3 where_radio.py
python3 where_1999.py
python3 frame.py
python3 plan.py
python3 plan_all.py
python3 evidence.py && python3 flank.py
python3 overview.py
python3 voi.py && python3 oneway.py
python3 top7.py
