set -eu
g++ -std=c++17 -O3 -march=native -fopenmp-simd -fPIC -shared poly.cpp -o poly.so
g++ -std=c++20 -O3 -ftrapv scoregrid.cpp -o scoregrid
