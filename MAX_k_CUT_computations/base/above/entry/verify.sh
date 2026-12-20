#!/bin/sh
set -eu
python verify_slices.py > slices.csv
python verify_broad.py > broad.log
python verify_finish.py > finish.csv
python verify_high.py > high.log
python verify_bounds.py > bounds.log
