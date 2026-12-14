#!/bin/sh
set -eu
w="$1"
mkdir -p "$w"
cd "$(dirname "$0")"
python3 generate.py "$w"
python3 upgrade.py "$w"
c++ -std=c++17 -O3 -iquote "$w" -iquote ../round8 all.cpp $(pkg-config --cflags --libs flint) -o "$w/all"

c++ -std=c++17 -O3 -iquote "$w" -iquote ../round8 arcs.cpp $(pkg-config --cflags --libs flint) -o "$w/arcs"
cc -O2 -fPIC -shared $(pkg-config --cflags flint) ../round5/coefficients.c $(pkg-config --libs flint) -o "$w/r.so"
c++ -std=c++17 -O3 degree72.cpp $(pkg-config --libs --cflags flint) -o "$w/d72"
