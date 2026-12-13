#!/bin/sh
# Launch in the project folder, with the Python virtual environment active.
set -eu
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p out/encounter
python3 encounter.py --case updated early ebyn --n 20000 >out/passes.txt
python3 encounter.py --case updated --n 20000 --accel >out/speed.txt
python3 encounter.py --case updated early --aim 90 60 --n 10000 --dt .025 >out/refine.txt
python3 sight_window.py --n 20000 >out/windows.txt
python3 sight_profile.py --n 20000 >out/profiles.txt
python3 sight_window.py --aim 60 90 --n 10000 --dt .025 >out/windows_fine.txt
python3 sight_profile.py --n 10000 --dt .025 >out/profiles_fine.txt
python3 lag_test.py >out/replication.txt
python3 draw_lag.py
cat out/replication.txt
