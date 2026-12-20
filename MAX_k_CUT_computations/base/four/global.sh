set -eu
bash build.sh
python3 planar_bound.py
python3 compact_check.py
python3 affine.py coefficients.json
python3 bound.py
