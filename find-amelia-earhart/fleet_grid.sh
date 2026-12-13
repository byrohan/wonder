#!/bin/sh
# Run with Python env active and in the project folder.
set -eu
mkdir -p out
c++ -O3 -std=c++17 -fPIC -shared nearest.cpp -o out/nearest.so
for radius in 90 60 120
do
    python3 fleet_trials.py --radius "$radius" --offsets 0 -11 11 -20 20 \
        --axis -200 -190 -180 -170 -160 -150 -140 -130 -120 -110 -100 -90 -80 -70 -60 -50 -40 -30 -20 -10 0 \
               10 20 30 40 50 60 70 80 90 100 110 120 130 131 140 143 150 160 170 180 190 200 \
        --rates .1 .2 .3 .4 .5 .6 --headings 270 285 300 315 330 \
        --out "out/fleet-$radius.csv"
done
