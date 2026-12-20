#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p scratch
python3 buildw.py
g++ -std=c++20 -Wall -O3 measure.cpp -o scratch/measure
python3 radgrid.py 5 6 7 8 9
python3 bound.py 5 6 7 8 9
