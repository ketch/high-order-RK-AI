# WORK=scratch_folder sh run_msolve.sh     [M] msolve on my equations (equations17.py), with f != 0; "empty" means that the basis is [1]
for P in 1000000007 2147482621; do for a in "Y2 4" "Y2 5" "Y2 6" "Y2 7" "Y1 4" "Y1 5" "Y1 6" "Y1 7" "Y0 7" "Y1 5 drop=1" "Y1 6 drop=1" "Y2 6 drop=2" "Y2 7 drop=2" "Y2 7 drop=1"; do
  set -- $a; f="$WORK/$1_$2_$3_$P"; rm -f "$f.out"; python3 equations17.py $1 $2 $P $3 > "$f.ms" && perl -e 'alarm 50; exec @ARGV' msolve -t 1 -g 2 -f "$f.ms" -o "$f.out" > /dev/null 2>&1
  e=$?; python3 - "$f.out" "$a" $P $e <<'PY'
import sys, os, re
fn, a, P, e = sys.argv[1:]; t = ''.join(l for l in open(fn) if l[0] != '#') if os.path.exists(fn) else ''
t = re.sub(r'\s', '', t).rstrip(':'); print(a, 'mod', P, ': exit', e, 'empty' if t == '[1]' else 'no output' if not t else 'not empty, basis with %d elements' % (t.count(',')+1), flush=True)
PY
done; done
