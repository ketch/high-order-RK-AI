#!/bin/sh
# Run from interior. All intermediate coefficients are rebuilt in the caller's temporary directory.
set -eu
work=$1
run() { python3 end_checks/limited.py 58 "$@"; }
export A2_NORM_LIB="$work/round4-norm.so" COORDINATE_LIB="$work/coordinates.so"
export SECTION_DET="$work/section-det" ENDPOINT_ORDERS="$work/endpoint-orders"
cc -O2 -shared -fPIC $(pkg-config --cflags flint) last_pair/a2_norm.c $(pkg-config --libs flint) -o "$A2_NORM_LIB"
cc -O2 -shared -fPIC $(pkg-config --cflags flint) round4/coordinates.c $(pkg-config --libs flint) -o "$COORDINATE_LIB"
cc -O2 $(pkg-config --cflags flint) last_pair/section_det.c $(pkg-config --libs flint) -o "$SECTION_DET"
cc -O2 $(pkg-config --cflags flint) round4/verify_cover.c $(pkg-config --libs flint) -o "$work/verify-cover"
c++ -std=c++17 -O2 $(pkg-config --cflags flint) round4/endpoint_orders.cpp $(pkg-config --libs flint) -o "$ENDPOINT_ORDERS"
run python3 last_pair/a2_global_norm.py
run python3 round4/endpoint_cover.py hyperplane "$work"
for first in 0 5 10 15 20 25 30 35 40; do
    run python3 round4/endpoint_cover.py batch "$work" "$first" "$((first+5))"
done
run python3 round4/endpoint_cover.py assemble "$work"
for equation in -1 0 1 2 3 4 5 6 7; do run "$work/verify-cover" "$work/integer-system" "$equation"; done
run python3 round4/endpoint_places.py tree "$work"
for i in $(seq 0 18); do run python3 round4/endpoint_places.py leaf "$work" "$i"; done
run python3 round4/endpoint_places.py total "$work"
for start in $(seq 2 1000 19002); do
    run python3 round4/same_point.py "$start" "$((start+1000))" "$work/norm-$start"
done
run python3 round4/same_point.py 20002 20045 "$work/norm-20002"
run python3 round4/same_point.py verify "$work"/norm-*
for c in 1 1/2; do
    for state in Ia Ib IIa; do run python3 ../bb/round4_scales.py "$state" "$c"; done
done
run python3 ../bb/round4_line.py
for state in Ia Ib IIa IIb; do run python3 ../bb/round4_degrees.py "$state"; done
