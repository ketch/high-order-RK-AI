#!/bin/sh
# sh run.sh COPY WORK: all programs of CHECK.md. COPY: scratch copy of the repository (for the authors' programs), WORK: scratch folder for the two C libraries and new logs.
# Needs python3 with sympy, a C compiler and FLINT 3 with pkg-config. One core, about 70 s in all.
set -e
cd "$(dirname "$0")"; COPY=$1; W=$2; mkdir -p "$W"
cc -shared -fPIC -O2 ../orders20_23_exact/ballc.c $(pkg-config --cflags --libs flint) -o "$W/ballc.so"
cc -shared -fPIC -O2 "$COPY/cgpt/order21/field.c" $(pkg-config --cflags --libs flint) -o "$W/field.so"
export BALLC="$W/ballc.so" RK21_FIELD="$W/field.so"
python3 -B ident.py | tee "$W/ident.log"
python3 -B modp.py | tee "$W/modp.log"
for p in 18 19; do python3 -B build.py $p | tee "$W/build$p.log"; python3 -B trees.py $p | tee "$W/trees$p.log"; done
python3 -B trees.py 19 theta | tee "$W/trees19_theta.log"
python3 -B controls.py | tee "$W/controls.log"
for p in 18 19; do python3 -B audit.py "$COPY" $p; done | tee "$W/audit.log"
python3 -B audit_controls.py "$COPY" | tee "$W/audit_controls.log"
