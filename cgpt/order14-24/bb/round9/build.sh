#!/bin/sh
set -eu
mkdir -p "$1"
w=$(cd "$1" && pwd)
cd "$(dirname "$0")"
sed -e '/^int main(/,$d' -e '/Output o=reflected(f,z);/r probe.hpp' ../round6/iib/sample.cpp > "$w/probe_sample.hpp"
c++ -std=c++17 -O3 -iquote "$w" -I../round6/iib probe.cpp $(pkg-config --libs --cflags flint) -o "$w/probe"
c++ -std=c++17 -O3 recon.cpp $(pkg-config --libs --cflags flint) -o "$w/recon"
c++ -std=c++17 -O3 -iquote "$w" -I../round6/iib fibre.cpp $(pkg-config --libs --cflags flint) -o "$w/fibre"
c++ -std=c++17 -O3 rows.cpp $(pkg-config --libs --cflags flint) -o "$w/rows9"
for mode in 4 324; do
  c++ -std=c++17 -O3 -DNN=$mode det.cpp $(pkg-config --libs --cflags flint) -o "$w/det$mode"
done
c++ -std=c++17 -O3 stack.cpp $(pkg-config --libs --cflags flint) -o "$w/stack9"
c++ -O3 -std=c++17 support.cpp $(pkg-config --libs --cflags flint) -o "$w/support"
sed -e '/E z=E(1)-c\*t\*inverse(u0);/r inject.hpp' ../round6/iib/sample.cpp > "$w/mod.cpp"
c++ -std=c++17 -O3 -I../round6/iib "$w/mod.cpp" $(pkg-config --libs --cflags flint) -o "$w/mod"
c++ -std=c++17 -O3 sf.cpp $(pkg-config --libs --cflags flint) -o "$w/sf"
cc -O2 -fPIC -shared g.c $(pkg-config --libs --cflags flint) -o "$w/g.so"
cc -O2 -fPIC -shared ../round5/interp.c $(pkg-config --libs --cflags flint) -o "$w/interp.so"
