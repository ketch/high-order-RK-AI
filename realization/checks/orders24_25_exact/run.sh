#!/bin/sh
# All runs of this check, one after the other, one core. Needs python3 with numpy, scipy, sympy, mpmath, a C compiler and FLINT 3.
# usage: sh run.sh COPY WORK LOGS     COPY: scratch copy of the repository (the authors' programs write files; cgpt/certify-24 must contain their results); WORK, LOGS: new folders
set -e
here=$(cd "$(dirname "$0")" && pwd); copy=$(cd "$1" && pwd); mkdir "$2" "$3"; logs=$(cd "$3" && pwd); cd "$2"; work=$(pwd); lib=$copy/realization/checks/orders20_23_exact
cc -shared -fPIC -O2 "$lib/ballc.c" $(pkg-config --cflags --libs flint) -o ballc.so
BALLC=$work/ballc.so; OMP_NUM_THREADS=1; OPENBLAS_NUM_THREADS=1; VECLIB_MAXIMUM_THREADS=1; PYTHONDONTWRITEBYTECODE=1; export BALLC OMP_NUM_THREADS OPENBLAS_NUM_THREADS VECLIB_MAXIMUM_THREADS PYTHONDONTWRITEBYTECODE
py() { out=$1; shift; echo "$out"; python3 -B "$@" > "$logs/$out.log" 2>&1; }
C=$copy/cgpt/certify-24; M=$copy/realization/moderate; K=$M/explicit7/data/k11_C1b.json
py libtest "$here/libtest.py"
mkdir before; cp "$copy"/search/solutions/s65_p24_cgpt.txt before/s65-p24.txt; cp "$copy"/search/solutions/s71_p25_cgpt.txt before/s71-p25.txt; cp "$C"/opening.json "$C"/opening25.json "$C"/predictor25.pkl before
py seed_rerun "$copy/cgpt/priority-work/seed22.py" seed.json
for w in open24 open25 pred 24 25; do py audit_$w "$here/audit.py" "$copy" seed.json $w; done
py dump_pred "$here/dump.py" "$copy" seed.json pred pred.json; for p in 24 25; do py dump_$p "$here/dump.py" "$copy" seed.json $p b$p.json; done
for f in before/*; do cmp "$f" "$C/$(basename "$f")"; done; echo "tableaux, openings and predictor of the authors reproduced byte for byte" | tee "$logs/compare.log"
py exact_opening24 "$lib/exact_opening.py" "$C/opening.json"; py exact_opening25 "$lib/exact_opening.py" "$C/opening25.json"
# first parts
py pred24 "$lib/p23.py" seed.json "$M/explicit3/data/q10B_sc.jsonl" 1 pred24.pkl 4000 moments
py pred25own "$here/pred25own.py" seed.json "$K" pred.json pred25.pkl "$C/predictor25.pkl" 4000
py pred25own_controls "$here/pred25own.py" seed.json "$K" pred.json none "$C/predictor25.pkl" 1600 controls
# second parts and full tableaux
a24="24 $M/explicit7/data/s24b_1.json $C/opening.json pred24.pkl b24.json $C/../../search/solutions/s65_p24_cgpt.txt $M/../../search/solutions/s65_p24_cgpt.txt 4000"
a25="25 $M/explicit8/data/s25c_2.json $C/opening25.json pred25.pkl b25.json $C/../../search/solutions/s71_p25_cgpt.txt $M/../../search/solutions/s71_p25_cgpt.txt 4000"
py second24 "$here/second.py" $a24 s65_310.txt; py second25 "$here/second.py" $a25 s71_310.txt
py second24_controls "$here/second.py" $a24 none controls; py second25_controls "$here/second.py" $a25 none controls; echo finished
