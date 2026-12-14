#!/bin/sh
set -eu
scratch=$1
export FLAG_DEGREES="$scratch/flag-degrees.so"
cc -O3 -shared -fPIC $(pkg-config --cflags flint) last_pair/flag_degrees.c $(pkg-config --libs flint) -o "$FLAG_DEGREES"
rows="$scratch/flag-degrees.log"
: > "$rows"
for subset in 12 13 14 15 23 24 25 34 35 45 123 124 125 134 135 145 234 235 245 345 1234 1235 1245 1345 2345; do
    python3 end_checks/limited.py 150 python3 -u last_pair/flags.py "$subset" >> "$rows"
done
# shape_degree.py already checked this line with the full integer resultants.
echo '[X] coordinates 12345 moving degree 123' >> "$rows"
cat "$rows"
python3 last_pair/flags.py total "$rows"
