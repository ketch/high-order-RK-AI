#!/bin/sh
# All runs of this check, one after the other (about 2 minutes, one core). Needs python3 with sympy and mpmath, a C compiler and FLINT 3.
# usage: sh run.sh COPY WORK LOGS     COPY: scratch copy of the repository (the authors' programs write files); WORK, LOGS: new folders
set -e
here=$(cd "$(dirname "$0")" && pwd); copy=$(cd "$1" && pwd); mkdir "$2" "$3"; logs=$(cd "$3" && pwd); cd "$2"; work=$(pwd)
cc -shared -fPIC -O2 "$here/ballc.c" $(pkg-config --cflags --libs flint) -o ballc.so; cc -shared -fPIC -O2 "$copy/cgpt/order21/field.c" $(pkg-config --cflags --libs flint) -o field.so
BALLC=$work/ballc.so; RK21_FIELD=$work/field.so; export BALLC RK21_FIELD
py() { out=$1; shift; echo "$out"; python3 -B "$@" > "$logs/$out.log" 2>&1; }
C=$copy/cgpt/certify-17-20-23; M=$copy/realization/moderate; D=$M/explicit20b/data; F="$D/s20_47_e2_1.first.json $D/s20_47_e2_1.json"; G=$M/explicit9/data/g23_1.json; Q=$M/explicit3/data/q10B_sc.jsonl
cp "$copy/search/solutions/s47_p20_cgpt.txt" s47-p20.txt; cp "$C/../../search/solutions/s60_p23_cgpt.txt" s60-p23.txt
# the authors' programs, with every choice recorded; their export; byte comparison
py ranks20 "$here/ranks.py" "$copy" 20 blocks20.json ids20.json
py ranks23 "$here/ranks.py" "$copy" 23 blocks23.json
rm -f "$C/s47-p20.txt" "$C/s60-p23.txt"; py export20_rerun "$C/export20.py" blocks20.json; py export23_rerun "$C/export23.py" blocks23.json; py audit20_rerun "$C/audit20.py" blocks20.json
cmp "$C/s47-p20.txt" s47-p20.txt; cmp "$C/s60-p23.txt" s60-p23.txt; echo "both tableaux reproduced byte for byte" | tee "$logs/compare.log"
py dump "$here/dump.py" "$copy" op20.json op23.json; py exact_opening20 "$here/exact_opening.py" op20.json; py exact_opening23 "$here/exact_opening.py" op23.json
# order 20
py joint20 "$here/joint20.py" $F joint20.pkl 4000; py joint20_controls "$here/joint20.py" $F none 4000 controls
P="$here/pred20.py joint20.pkl $F $D/s20_47_e2_B.seed $C/gauges20.json"; py pred20 $P pred20.pkl 4000 ids20.json; py pred20_controls $P none 4000 controls
py second20 "$here/second20.py" joint20.pkl $F op20.json pred20.pkl s47-p20.txt "$copy/search/solutions/s47_p20_cgpt.txt" 4000 s47_310.txt
# order 23
py seed22_rerun "$copy/cgpt/priority-work/seed22.py" seed22.json; P="$here/p23.py seed22.json $Q 2"; py p23 $P pred23.pkl 4000 moments blocks23.json; py p23_controls $P none 4000 moments controls
py adj23 "$here/adj23.py" "$G" pred23.pkl adj23.pkl 4000; py adj23_controls "$here/adj23.py" "$G" pred23.pkl none 4000 controls
py second23 "$here/second23.py" "$G" pred23.pkl adj23.pkl op23.json s60-p23.txt "$M/../../search/solutions/s60_p23_cgpt.txt" 4000 s60_310.txt
# the files read back
for a in "s47-p20.txt 20" "$copy/search/solutions/s47_p20_cgpt.txt 20" "s47_310.txt 20" "s60-p23.txt 23" "$M/../../search/solutions/s60_p23_cgpt.txt 23" "s60_310.txt 23"; do python3 -B "$here/readback.py" $a -130; done > "$logs/readback.log"
for a in "s47-p20.txt 47 20" "s60-p23.txt 60 23"; do python3 -B "$copy/realization/checks/tools/series_test_own.py" $a; done > "$logs/series.log"; echo finished
