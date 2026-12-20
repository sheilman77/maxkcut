#!/bin/bash
set -eu
cd "$(dirname "$0")"
mkdir -p scratch
python3 grid.py 2
g++ -Wall -O3 -std=c++20 support.cpp -o scratch/check
scratch/check < prices.txt > scratch/out.txt
python3 angcheck.py
python3 verify.py
