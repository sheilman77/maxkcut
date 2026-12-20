#!/bin/sh
set -eu
cd "$(dirname "$0")"
python constants.py
python genrad.py &
g=$!
python weighted.py &
w=$!
python weighted3.py
wait "$w"
wait "$g"
echo 'All local inequalities and certificates verified.'
