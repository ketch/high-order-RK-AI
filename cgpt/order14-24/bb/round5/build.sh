#!/bin/sh
# Run in cgpt/order14-24. Put every generated executable and table in the supplied directory.
set -eu
w=$1
d=bb/round5
for spec in "interior/poly.c:p.so" "quotient.c:q.so" "$d/coefficients.c:r.so" "$d/interp.c:interp.so"; do
    cc -O2 -fPIC -shared $(pkg-config --cflags flint) "${spec%:*}" $(pkg-config --libs flint) -o "$w/${spec#*:}"
done
for name in trace factor support exact; do
    extra=''
    if [ "$name" = exact ]; then extra='-lgmpxx -lgmp'; fi
    c++ -std=c++17 -O2 $(pkg-config --cflags flint) "$d/$name.cpp" $(pkg-config --libs flint) $extra -o "$w/$name"
done
