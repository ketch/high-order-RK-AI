"""Certificates for the stored rational methods of the general construction, p = 3..12 (RKGen, part cert).

Usage:
    python3 gen_small.py P [P ...] [--write] [--maxrecdepth=N]

For each order P:
  1. candidates: the stored rational methods of order P in realization/checks/cgpt_count_bound_{a,b}/methods/
     (files *_tri_rational.txt, *_trigen_rational.txt, *_refined_eval_q.txt, *_refined_generic_q.txt) whose stage
     count equals EXPECTED[P] (= construction(P) of figures/stage_bounds.py; checked against that code below);
  2. every candidate is checked exactly with realization/checks/tools/spancheck/spancheck.py: all conditions hold
     through order P (exit 0) and some condition of order P+1 fails (exit 1); otherwise the program stops;
  3. the candidate with the fewest decimal digits in its tableau (sum over the nonzero entries of A and b of the
     digits of numerator and denominator) is chosen;
  4. a span-closure certificate is generated with lean/notes/short/attain/gen_cert.py (imported read-only), with
     both pivot rules; the one with fewer core rational operations in the check is kept. It is checked by the
     Python mirror of the Lean checker (gen_cert.check) and by check_lower;
  5. with --write: the Lean data file lean/RKGen/Small/CertP{P}.lean is written (it must not exist); with
     --maxrecdepth=N the definition and the two kernel checks get `set_option maxRecDepth N in` (needed for p >= 11:
     the default limit is reached while elaborating the certificate's list literals).

Tableau entries are converted from the input file by program (tabio), never typed by hand.
Exit status 0 = all done; any failure raises (fail fast).
"""
import hashlib
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
ATTAIN = os.path.join(ROOT, 'lean', 'notes', 'short', 'attain')
SPAN = os.path.join(ROOT, 'realization', 'checks', 'tools', 'spancheck')
OUTDIR = os.path.join(ROOT, 'lean', 'RKGen', 'Small')
METHOD_DIRS = [os.path.join(ROOT, 'realization', 'checks', 'cgpt_count_bound_a', 'methods'),
               os.path.join(ROOT, 'realization', 'checks', 'cgpt_count_bound_b', 'methods')]

sys.path.insert(0, ATTAIN)
import gen_cert  # noqa: E402  (read-only use)
import tabio  # noqa: E402  (imported by gen_cert from the spancheck folder; read-only use)

EXPECTED = {3: 3, 4: 5, 5: 7, 6: 11, 7: 16, 8: 19, 9: 22, 10: 28, 11: 35, 12: 39}


def check_expected():
    """EXPECTED must agree with construction(p) of figures/stage_bounds.py: the function's source is taken from that
    file by program (ast) and executed alone (running the whole file would write the figure)."""
    import ast
    path = os.path.join(ROOT, 'figures', 'stage_bounds.py')
    tree = ast.parse(open(path).read(), path)
    fns = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'construction']
    if len(fns) != 1:
        raise SystemExit('construction() not found in %s' % path)
    ns = {}
    exec(compile(ast.Module(body=fns, type_ignores=[]), path, 'exec'), ns)
    cons = ns['construction']
    for p, s in EXPECTED.items():
        if cons(p) != s:
            raise SystemExit('construction(%d) = %r differs from EXPECTED %d' % (p, cons(p), s))


def candidates(P):
    pat = re.compile(r's(\d+)_p(\d+)_(tri_rational|trigen_rational|refined_eval_q|refined_generic_q)\.txt$')
    out = []
    for d in METHOD_DIRS:
        for f in sorted(os.listdir(d)):
            m = pat.match(f)
            if m and int(m.group(2)) == P:
                if int(m.group(1)) != EXPECTED[P]:
                    raise SystemExit('%s: stage count %s, expected %d' % (f, m.group(1), EXPECTED[P]))
                out.append(os.path.join(d, f))
    if not out:
        raise SystemExit('no candidate file for order %d' % P)
    return out


def spancheck(path, P):
    def run(q):
        r = subprocess.run([sys.executable, os.path.join(SPAN, 'spancheck.py'), path, str(q)],
                           capture_output=True, text=True)
        lines = [L for L in r.stdout.splitlines() if L.startswith('[')]
        return r.returncode, (lines[0] if lines else r.stdout + r.stderr)
    e1, l1 = run(P)
    e2, l2 = run(P + 1)
    if e1 != 0 or not l1.startswith('[X] all rooted-tree conditions through order %d hold over Q' % P):
        raise SystemExit('spancheck at order %d fails for %s: %s' % (P, path, l1))
    if e2 != 1 or not l2.startswith('[X] first failure at order %d' % (P + 1)):
        raise SystemExit('spancheck at order %d does not fail for %s: %s' % (P + 1, path, l2))
    return l1, l2[:120]


def tableau_digits(T):
    tot = 0
    for i in range(T.s):
        for x in list(T.A[i]) + [T.b[i]]:
            for c in x:
                if c != 0:
                    tot += len(str(abs(c.numerator))) + len(str(c.denominator))
    return tot


def lean_q(x):
    n, d = x.numerator, x.denominator
    return ('qp %d %d' % (n, d)) if n >= 0 else ('qm %d %d' % (-n, d))


def lean_list(xs):
    return '[' + ', '.join(lean_q(x) for x in xs) + ']'


def write_lean(P, src, s, A, b, B, nE, nM, ops, rule, recdepth=None):
    path = os.path.join(OUTDIR, 'CertP%d.lean' % P)
    md5 = hashlib.md5(open(src, 'rb').read()).hexdigest()
    rel = os.path.relpath(src, ROOT)
    nm = 'gc_cert%d' % P
    out = ['import RKShort.Attain.Arith', '',
           '/-!',
           '# Span-closure certificate `%s` (generated; do not edit)' % nm, '',
           'Generated by `lean/notes/gen/small/gen_small.py` (with `lean/notes/short/attain/gen_cert.py`, pivot rule',
           '`%s`) from `%s` (md5 %s), order %d.' % (rule, rel, md5, P),
           'Tableau entries converted from the input file by program. %d basis vectors besides the leaf;' % len(B),
           'the checker evaluates %d extensions and %d products (%d core rational operations).' % (nE, nM, ops),
           'Checked in Python by the mirror checker.',
           '-/', '',
           'namespace RKGen.Small', '',
           'open RKShort.Attain', '']
    rd = ('set_option maxRecDepth %d in\n' % recdepth) if recdepth else ''
    out += [rd + '/-- Certificate for `%s`, order %d. -/' % (rel, P),
            'def %s : Cert ℚ where' % nm,
           '  s := %d' % s,
           '  p := %d' % P,
           '  A := [' + ',\n    '.join(lean_list(row) for row in A) + ']',
           '  b := ' + lean_list(b)]
    vecs = ['⟨⟨%s,\n      %s⟩, %d, %d⟩' % (lean_list(e['v'][0]), lean_list(e['v'][1]), e['grade'], e['piv'])
            for e in B]
    out.append('  B := [' + ',\n    '.join(vecs) + ']')
    out += ['',
            rd + '/-- Kernel check of `%s`. -/' % nm,
            'theorem %s_check : check ratArith %s = true := by decide +kernel' % (nm, nm), '',
            rd + '/-- Kernel check that the tableau of `%s` is strictly lower triangular. -/' % nm,
            'theorem %s_lower : checkLower ratArith %s = true := by decide +kernel' % (nm, nm), '',
            'end RKGen.Small']
    with open(path, 'x') as f:
        f.write('\n'.join(out) + '\n')
    return path


def do(P, write, recdepth=None):
    cands = candidates(P)
    info = []
    for c in cands:
        l1, l2 = spancheck(c, P)
        T = tabio.read_tableau(c)
        if T.tower is not None or T.m is not None:
            raise SystemExit('%s is not over Q' % c)
        info.append((tableau_digits(T), c, T, l1, l2))
        print('  %-34s digits %6d | %s | p+1: %s' % (os.path.basename(c), info[-1][0], l1, l2))
    info.sort(key=lambda t: t[0])
    dig, src, T, _, _ = info[0]
    levels, conv, rels = gen_cert.build_arith(T)
    ar = levels[-1]
    s = T.s
    A = [[conv(T.A[i][j]) for j in range(s)] for i in range(s)]
    b = [conv(T.b[i]) for i in range(s)]
    if not gen_cert.check_lower(ar, A):
        raise SystemExit('A is not strictly lower triangular')
    best = None
    for rule in ('first', 'small'):
        B = gen_cert.generate(ar, s, P, A, b, rule)
        gen_cert.OPS['add'] = gen_cert.OPS['mul'] = 0
        ok, nE, nM = gen_cert.check(ar, s, P, A, b, B)
        if not ok:
            raise SystemExit('internal error: certificate rejected by the mirror checker')
        ops = gen_cert.OPS['add'] + gen_cert.OPS['mul']
        st = gen_cert.stats(ar, A, b, B)
        print('  pivot %-5s: %d vectors, E %d, M %d, ops %d, cert digits %d (max %d)'
              % (rule, len(B), nE, nM, ops, st['total digits'], st['max digits (num+den)']))
        if best is None or ops < best[0]:
            best = (ops, rule, B, nE, nM)
    ops, rule, B, nE, nM = best
    print('p=%d: chosen %s (tableau digits %d), pivot %s, %d core rational operations'
          % (P, os.path.relpath(src, ROOT), dig, rule, ops))
    if write:
        print('  written', write_lean(P, src, s, A, b, B, nE, nM, ops, rule, recdepth))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    write = '--write' in sys.argv[1:]
    rd = [int(a.split('=')[1]) for a in sys.argv[1:] if a.startswith('--maxrecdepth=')]
    check_expected()
    for a in args:
        do(int(a), write, rd[0] if rd else None)


if __name__ == '__main__':
    main()
