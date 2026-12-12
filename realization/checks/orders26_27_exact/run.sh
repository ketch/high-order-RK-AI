#!/bin/sh
# All runs of this check, one after the other, one core, about 8 minutes; no run takes more than about 90 s. Needs python3 with numpy, scipy, sympy, mpmath, a C compiler and FLINT 3.
# usage: sh run.sh COPY WORK LOGS     COPY: scratch copy of the repository (the authors' programs write files; cgpt/certify-26-27 must contain their results); WORK, LOGS: new folders
set -e
here=$(cd "$(dirname "$0")" && pwd); copy=$(cd "$1" && pwd); mkdir "$2" "$3"; logs=$(cd "$3" && pwd); cd "$2"; work=$(pwd); K=$copy/realization/checks; lib=$K/orders20_23_exact
cc -shared -fPIC -O2 "$lib/ballc.c" $(pkg-config --cflags --libs flint) -o ballc.so
BALLC=$work/ballc.so; OMP_NUM_THREADS=1; OPENBLAS_NUM_THREADS=1; VECLIB_MAXIMUM_THREADS=1; PYTHONDONTWRITEBYTECODE=1; export BALLC OMP_NUM_THREADS OPENBLAS_NUM_THREADS VECLIB_MAXIMUM_THREADS PYTHONDONTWRITEBYTECODE
py() { out=$1; shift; echo "$out"; python3 -B "$@" > "$logs/$out.log" 2>&1; }
E=$copy/cgpt/certify-26-27; C=$copy/cgpt/certify-24; M7=$copy/realization/moderate/explicit7; M8=$copy/realization/moderate/explicit8
# the authors' programs, with an audit of their choices
mkdir before; cp "$E"/*.json "$E"/*.pkl before; cp "$copy"/search/solutions/s76_p26_cgpt.txt before/s76-p26.txt; cp "$copy"/search/solutions/s83_p27_cgpt.txt before/s83-p27.txt
py authors_identities "$E/identities.py"; py authors_seed27 "$E/seed27.py"; py dump_pred "$here/dump.py" "$copy" pred dpred.json
for p in 26 27; do RK_CERT_ORDER=$p; export RK_CERT_ORDER; py authors_open$p "$E/make_open.py"; py exact_opening$p "$lib/exact_opening.py" "$E/opening$p.json"; py authors_tail$p "$E/certificate.py"; done
# predictor of (A): written again from its sources (checked in ../orders24_25_exact), compared with the hash in the authors' run.sh; then the other formulation of the earlier check
rm -f "$C/predictor25.pkl"; py seed22 "$copy/cgpt/priority-work/seed22.py" seed22.json; py dump_pred25 "$K/orders24_25_exact/dump.py" "$copy" seed22.json pred dpred25.json
python3 -c "import hashlib,sys; h=hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest(); print('predictor25.pkl written again, SHA-256', h); assert h in open(sys.argv[2]).read()" "$C/predictor25.pkl" "$E/run.sh" > "$logs/compare.log"
py pred25own "$K/orders24_25_exact/pred25own.py" seed22.json "$M7/data/k11_C1b.json" dpred25.json pred25own.pkl "$C/predictor25.pkl" 4000
for p in 26 27; do py dump_$p "$here/dump.py" "$copy" $p d$p.json; done
for f in before/*; do cmp "$f" "$E/$(basename "$f")"; done; echo "all .json, .pkl files and both tableaux of cgpt/certify-26-27 reproduced byte for byte" >> "$logs/compare.log"
# own programs: seed, predictor, second parts
F2=$copy/search/solutions/s25_p14_realization_minerr.txt; py ident27 "$here/ident27.py"
py seedown "$here/seedown.py" "$F2" "$E/seed27.json" myseed.json 3000; py seedtrees "$here/seedtrees.py" myseed.json "$E/seed27.json" 1600 100; py seedown_controls "$here/seedown.py" "$F2" "$E/seed27.json" none 1600 controls
py pred27own "$here/pred27own.py" myseed.json "$M7/data/k12_B1.json" dpred.json pred27own.pkl "$E/predictor27.pkl" 4000; py pred27own_controls "$here/pred27own.py" myseed.json "$M7/data/k12_B1.json" dpred.json none "$E/predictor27.pkl" 1600 controls
a26="26 $M8/data/t26c_1.json $E/opening26.json pred25own.pkl d26.json $E/../../search/solutions/s76_p26_cgpt.txt $M8/../../../search/solutions/s76_p26_cgpt.txt"; a27="27 $M8/data/t27d_1.json $E/opening27.json pred27own.pkl d27.json $E/../../search/solutions/s83_p27_cgpt.txt $M8/../../../search/solutions/s83_p27_cgpt.txt"
py second26 "$here/second.py" $a26 4000 s76_310.txt; py second27 "$here/second.py" $a27 4000 s83_310.txt; py compare26 "$here/compare.py" s76_310.txt "$E/../../search/solutions/s76_p26_cgpt.txt"; py compare27 "$here/compare.py" s83_310.txt "$E/../../search/solutions/s83_p27_cgpt.txt"
py second26_controls "$here/second.py" $a26 3000 none controls; py second27_controls "$here/second.py" $a27 3000 none controls; echo finished
