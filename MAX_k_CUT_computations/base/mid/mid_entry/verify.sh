#!/bin/sh
set -eu
python width.py $(seq 18 50) >all.log
python finish.py >entry.csv
