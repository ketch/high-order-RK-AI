#!/bin/bash
# Minimal demonstration of the msolve 0.11.0 input defect over prime fields (2026-12-09).
# Each input is the single polynomial x - a (or x + a) modulo P; the correct reduced Groebner basis
# is x - (a mod P).  msolve reads integers with |a| >= 2^63 as 2^63 - 1 (positive) or -2^63
# (negative), like C strtol saturating; in characteristic 0 the same files are read correctly.
MSOLVE=${MSOLVE:-msolve}
d=$(mktemp -d)
for P in 65521 1073741827; do
  for s in "-9223372036854775807" "-9223372036854775808" "-18446744073709551617" "-100000000000000000000" "+100000000000000000000"; do
    printf "x\n%s\nx%s\n" "$P" "$s" > "$d/t.ms"
    "$MSOLVE" -g 2 -f "$d/t.ms" -o "$d/t.out" > /dev/null 2>&1
    got=$(grep -v '^#' "$d/t.out" | tr -d '\n ')
    want=$(python3 -c "print('[1*x^1+%d]:' % ((${s}) % $P))")
    echo "P=$P  x${s}:  msolve $got  correct $want  $( [ "$got" = "$want" ] && echo ok || echo WRONG)"
  done
done
printf "x\n0\nx-100000000000000000000\n" > "$d/t.ms"; "$MSOLVE" -g 2 -f "$d/t.ms" -o "$d/t.out" > /dev/null 2>&1
echo "char 0, x-10^20: $(grep -v '^#' "$d/t.out" | tr -d '\n ')"
rm -rf "$d"
