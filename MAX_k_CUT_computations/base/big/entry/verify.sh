#!/bin/sh
set -eu
python verify_slices.py > slices.csv
python batch.py > dwide.log
python near.py > dnear.log
python verify_endgame.py > endgame.csv
