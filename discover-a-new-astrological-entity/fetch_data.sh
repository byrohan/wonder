#!/bin/sh
# Downloads the public JPL ephemerides (DE440s 32 MB, DE440 115 MB) into data/
set -e
cd "$(dirname "$0")"
mkdir -p data
[ -f data/de440s.bsp ] || curl -sS -o data/de440s.bsp https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp
[ -f data/de440.bsp ]  || curl -sS -o data/de440.bsp  https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440.bsp
