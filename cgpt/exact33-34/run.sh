#!/bin/sh
# Replay one or all isolated roots, including the original algebraic seeds.
set -eu
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../.." && pwd)
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
export BALLC="$work/ball.so" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONUNBUFFERED=1
run() { python3 -B "$root/cgpt/order14-24/interior/end_checks/limited.py" 58 python3 -B "$@"; }
cc -shared -fPIC -O2 "$here/matrix.c" $(pkg-config --cflags --libs flint) -o "$BALLC"
cp "$here"/certificates/*.json "$work/"
if [ "$#" -eq 0 ]; then set -- A33t_1 A33t_2 A33u_1 B34a_1 B34a_59; fi
case " $* " in *" A33"*) run "$root/cgpt/order33/seed18.py" "$work/seed18.txt";; esac
case " $* " in *" B34"*)
    d="$root/realization/moderate/explicit20b/data"
    run "$root/realization/checks/orders20_23_exact/joint20.py" "$d/s20_47_e2_1.first.json" "$d/s20_47_e2_1.json" "$work/joint20.pkl" 4000
    run "$here/seed20_prep.py" "$work"
    run "$here/open.py" seed20 "$work/op20.json"
    run "$here/seed20.py" "$work" "$work"
    ;; esac
for tag do
    case "$tag" in
        A33t_1|A33t_2) pred=k16T1; p=33; s=122;;
        A33u_1) pred=k16T2; p=33; s=122;;
        B34a_1|B34a_59) pred=k17T1; p=34; s=131;;
        *) echo "Unknown method $tag" >&2; exit 2;;
    esac
    if [ ! -f "$work/$pred-predictor.json" ]; then
        run "$here/predict.py" "$work" "$pred" box
        run "$here/predict.py" "$work" "$pred" output
        run "$here/forward.py" "$work" "$pred"
    fi
    base=erk${p}_${s}_${tag}
    # The first two order-33 archives use the same exact opening.
    if [ "$tag" = A33t_2 ] && [ -f "$work/erk33_122_A33t_1-open.json" ]; then
        cp "$work/erk33_122_A33t_1-open.json" "$work/$base-open.json"
    else
        run "$here/open.py" "$root/search/solutions/s${s}_p${p}_exact${tag}.txt" "$work/$base-open.json"
    fi
    run "$here/opening_span.py" "$work/$base-open.json"
    run "$here/correct.py" "$work" "$tag" box
    run "$here/correct.py" "$work" "$tag" join
    filename=s${s}_p${p}_exact${tag}.txt
    cmp "$work/$filename" "$root/search/solutions/$filename"
    echo "Verified every byte of $filename"
done
