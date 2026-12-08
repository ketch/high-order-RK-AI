#!/bin/sh
set -eu
cd "$(dirname "$0")/../.."
out=cgpt/certify-26-27
lib=realization/checks/orders20_23_exact
tests=realization/checks/tools
export PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d "$out/work.XXXXXX")
trap 'rm -rf "$work"' EXIT
BALLC="$(pwd)/$work/ballc.so"
export BALLC
cc -shared -fPIC -O2 "$lib/ballc.c" $(pkg-config --cflags --libs flint) -o "$BALLC"
for p in 26 27; do
    RK_CERT_ORDER=$p
    export RK_CERT_ORDER
    if [ "$p" = 26 ]; then
        n=76
        python3 -B -c "from pathlib import Path; import hashlib; assert hashlib.sha256(Path('cgpt/certify-24/predictor25.pkl').read_bytes()).hexdigest()=='0f0272a84093ae735258831ed2b46c68179964cf233b44f86f4a135c819cdfd5'"
    else
        n=83
        python3 -B "$out/identities.py" > "$out/identities.log"
        python3 -B "$out/seed27.py" > "$out/seed27.log"
        python3 -B "$out/predict27.py" > "$out/predict27.log"
    fi
    python3 -B "$out/make_open.py" > "$out/open$p.log"
    python3 -B "$lib/exact_opening.py" "$out/opening$p.json" >> "$out/open$p.log"
    python3 -B "$out/certificate.py" > "$out/tail$p.log"
    python3 -B "$out/build.py" > "$out/build$p.log"
    python3 -B "$tests/forest_random.py" "$out/s$n-p$p.txt" "$n" "$p" 7 135 > "$out/forest$p.log"
    python3 -B "$tests/series_test_own.py" "$out/s$n-p$p.txt" "$n" "$p" > "$out/series$p.log"
done
python3 -B "$out/verify.py" > "$out/checks.log"
cat "$out/checks.log"
