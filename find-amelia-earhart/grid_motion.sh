#!/bin/sh
# Sensitivity grid. Run after moving_line.py. Uses the same regional cache.
set -eu
for radius in 60 90 120
do
    python3 moving_line.py --radius "$radius" --offsets -20 -11 0 11 20 \
        --headings 270 285 300 315 330 --rates .1 .2 .3 .4 .5 .6 \
        --out "out/sweep-$radius.csv"
done
