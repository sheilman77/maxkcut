#!/bin/sh
set -eu
g++ -std=c++17 -O3 -ffp-contract=off excess.cpp -o excess
./excess 80 10 3.23 2.00
python3 excess.py
