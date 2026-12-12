"""Compare spancheck (exact mode) with brute-force enumeration of all rooted trees on the cases in inputs/cases.txt.

For each case and each factor checked: (1) the first failing order agrees; (2) the tree reported by spancheck is one of
the failing trees of that order found by brute force; (3) the dimension of the joint span through each grade
0..P-1 (spancheck with test=False: number of retained candidates of grade <= g) equals the rank of all joint
vectors of trees of order <= g+1 (brute force). Also the file is run once through the command-line interface.
usage: python3 run_bruteforce.py [name-substring ...]
"""
import os
import subprocess
import sys
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, TOOL)
from brute import brute, QField, NField, tree_value  # noqa: E402
from tabio import read_tableau  # noqa: E402
from spancheck import run_exact_nf, tree_str  # noqa: E402
from rings import pmonic  # noqa: E402

# reference factors for the ring cases (m = (x^2-3)(x^2-2)); brute force needs a field
RING = {'gauss2_ring_r3': [[F(-3), F(0), F(1)]], 'gauss2_ring_r2': [[F(-2), F(0), F(1)]],
        'gauss2_ring_noroot': [[F(-3), F(0), F(1)], [F(-2), F(0), F(1)]]}


def main(filters):
    lines = open(os.path.join(HERE, 'inputs', 'cases.txt')).read().split('\n')
    allok, n = True, 0
    for ln in lines:
        if not ln.strip():
            continue
        name, p = ln.split()
        p = int(p)
        if filters and not any(f in name for f in filters):
            continue
        path = os.path.join(HERE, 'inputs', name)
        T = read_tableau(path)
        t0 = time.time()
        out = run_exact_nf(T, p, True, log=lambda s: None)
        out_dims = run_exact_nf(T, p, False, log=lambda s: None)
        t_span = time.time() - t0
        key = name[:-4]
        if T.m is None:
            refs = [(None, QField())]
        elif key in RING:
            refs = [(pmonic(f), NField(f)) for f in RING[key]]
        else:
            refs = [(pmonic(T.m), NField(T.m))]
        if len(out) != len(refs):
            print('%-28s DISAGREE: spancheck checked %d factor(s), reference has %d' % (name, len(out), len(refs)))
            allok = False
            continue
        for (g, res) in out:
            ref = [r for r in refs if r[0] is None or r[0] == list(g)]
            if len(ref) != 1:
                print('%-28s DISAGREE: factor %s not among the reference factors' % (name, g))
                allok = False
                continue
            Fld = ref[0][1]
            dres = [d for gg, d in out_dims if list(gg) == list(g)][0]
            t1 = time.time()
            first, failing, dims = brute(T.A, T.b, p, Fld)
            t_brute = time.time() - t1
            sdims, c = [], 0
            for gr in range(p):
                c += sum(1 for x in dres['grades'] if x == gr)
                sdims.append(c)
            ok = (first == res['fail_order']) and (sdims == dims)
            if res['fail_order'] is not None:
                ok &= res['tree'] in failing and not Fld.iszero(tree_value(T.A, T.b, res['tree'], Fld))
            allok &= ok
            n += 1
            print('%-28s %s s=%2d P=%2d deg=%d | brute: first fail %s (%d failing trees), dims %s | spancheck: '
                  'first fail %s, tree %s, %d candidates, dims %s | %.2f s vs %.2f s | %s' % (
                      name, 'ERK ' if T.explicit() else ('DIRK' if T.lower() else 'IRK '), T.s, p, len(g) - 1,
                      first, len(failing), dims, res['fail_order'], tree_str(res['tree']) if res['tree'] is not None
                      else '-', res['evaluated'], sdims, t_span, t_brute, 'AGREE' if ok else 'DISAGREE'))
            sys.stdout.flush()
        # command-line run (exit status 0 = all hold, 1 = a failure)
        r = subprocess.run([sys.executable, os.path.join(TOOL, 'spancheck.py'), path, str(p)], capture_output=True,
                           text=True)
        want = 0 if all(res['ok'] for _, res in out) else 1
        if r.returncode != want:
            print('%-28s CLI exit status %d, expected %d:\n%s' % (name, r.returncode, want, r.stdout + r.stderr))
            allok = False
    print('comparisons: %d; all agree: %s' % (n, allok))
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
