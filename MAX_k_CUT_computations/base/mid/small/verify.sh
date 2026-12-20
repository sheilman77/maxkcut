#!/bin/sh
set -eu
cd "$(dirname "$0")"
python -B fourier.py &
w=$!
python -B verify_small.py
wait "$w"
echo 'Additional local estimates verified.'
