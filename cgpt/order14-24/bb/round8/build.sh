#!/bin/sh
set -eu
w=$1
mkdir -p "$w"
cd "$(dirname "$0")"
w=$(cd "$w" && pwd)
sed '/^int main(/,$d' ../round6/iib/sample.cpp > "$w/sampler.hpp"
c++ -O3 -std=c++17 -I../round6/iib -I"$w" crt.cpp $(pkg-config --cflags --libs flint) -lgmpxx -lgmp -o "$w/crt8"
c++ -std=c++17 -O3 exact.cpp $(pkg-config --cflags --libs flint) -o "$w/ea"
sed -e '/^int main(/,$d' -e '/Output o=reflected(f,z);/a\
 if(!strcmp(mode,"pencil")){capture(D,c,o.trace);return;}
' ../round6/iib/sample.cpp > "$w/pencil_sampler.hpp"

extra=
case "$(uname -s)" in
 Darwin) extra="-DAPPLE_BLAS -DACCELERATE_NEW_LAPACK -framework Accelerate" ;;
esac
if [ -n "${CBLAS_FLAGS:-}" ]; then extra="-DUSE_CBLAS $CBLAS_FLAGS";fi
for j in 2 3;do
 c++ -O3 -std=c++17 -DLAYERS=$j -I../round6/iib -I"$w" pencil.cpp $(pkg-config --cflags --libs flint) $extra -o "$w/pencil$j"
done
c++ -O3 -std=c++17 detprobe.cpp $(pkg-config --cflags --libs flint) -o "$w/detprobe"
c++ -O3 -std=c++17 lift.cpp $(pkg-config --cflags --libs flint) -o "$w/lift8"
