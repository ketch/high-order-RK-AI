#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
out=cgpt/certify-24
lib=realization/checks/orders20_23_exact
tests=realization/checks/tools
export PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d "$out/work.XXXXXX")
trap 'rm -rf "$work"' EXIT
TMPDIR="$(pwd)/$work"
BALLC="$TMPDIR/ballc.so"
export TMPDIR BALLC
cc -shared -fPIC -O2 "$lib/ballc.c" $(pkg-config --cflags --libs flint) -o "$BALLC"
python3 -B cgpt/priority-work/seed22.py "$work/seed.json" > "$out/seed.log"
python3 -B "$lib/p23.py" "$work/seed.json" realization/moderate/explicit3/data/q10B_sc.jsonl 1 "$out/predictor.pkl" 4000 moments > "$out/predictor.log"
for p in 24 25; do
    RK_CERT_ORDER=$p
    export RK_CERT_ORDER
    if [ "$p" = 24 ]; then tag=; n=65; else
        tag=25; n=71
        RK_CERT_ORDER=24 python3 -B "$out/predict25.py" "$work/seed.json" > "$out/predict25.log"
    fi
    python3 -B "$out/open24.py" > "$out/opening$tag.log"
    python3 -B "$lib/exact_opening.py" "$out/opening$tag.json" >> "$out/opening$tag.log"
    python3 -B "$out/certificate.py" > "$out/tail$tag.log"
    python3 -B "$out/build.py" > "$out/build$tag.log"
    python3 -B "$tests/forest_random.py" "$out/s$n-p$p.txt" "$n" "$p" 7 135 > "$out/forest$p.log"
    python3 -B "$tests/series_test_own.py" "$out/s$n-p$p.txt" "$n" "$p" > "$out/series$p.log"
done
python3 -B "$out/verify_logs.py"
