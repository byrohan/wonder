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
