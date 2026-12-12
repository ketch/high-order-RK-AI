#!/bin/sh
# Replay archived isolating boxes, then compare every exported coefficient.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
cd "$root"
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
export BALLC="$w/ball.so" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
share=cgpt/exact33-34
cc -shared -fPIC -O2 "$share/matrix.c" $(pkg-config --cflags --libs flint) -o "$BALLC"
run() { python3 -B cgpt/order14-24/interior/end_checks/limited.py 58 python3 -B "$@"; }
cp "$here"/certificates/*.json "$w"
if [ "$#" -eq 0 ]; then set -- 28 31 32; fi
check_tail() {
    tag=$1
    run "$share/correct.py" "$w" "$tag" box
    run "$share/correct.py" "$w" "$tag" join
    out=s${s}_p${p}_exact${tag}.txt
    cmp "$w/$out" "$here/tableaux/$out"
    echo "Verified every coefficient in $out"
}
opening() {
    file=erk${p}_${s}_$1
    run "$share/open.py" "$2" "$w/$file-open.json"
    run "$share/opening_span.py" "$w/$file-open.json"
}
for p do
    case "$p" in
        28|31)
            if [ "$p" = 28 ]; then tag=b28w_1; s=88; else tag=j31P_94; s=107; fi
            run "$here/predictor.py" "$w" "$p" box
            run "$here/predictor.py" "$w" "$p" output
            opening "$tag" "realization/moderate/explicit13/methods/erk${p}_${s}_a.txt"
            check_tail "$tag"
            ;;
        32)
            s=115
            run cgpt/order33/seed18.py "$w/seed18.txt"
            run "$here/recover32.py" "$w" 231 first
            run "$share/predict.py" "$w" k15_recovered box
            run "$share/predict.py" "$w" k15_recovered output
            run "$share/forward.py" "$w" k15_recovered
            cp "$w/k15_recovered-predictor.json" "$w/pred32-predictor.json"
            for line in 120 231; do
                tag=Z32s_$line
                opening "$tag" "realization/diag32/methods/erk32_115_${tag}d.txt"
                run "$here/recover32.py" "$w" "$line" second
                check_tail "$tag"
            done
            ;;
        *) echo "Choose 28, 31 or 32. Orders 29 and 30 have their own project verifiers." >&2; exit 2;;
    esac
done
