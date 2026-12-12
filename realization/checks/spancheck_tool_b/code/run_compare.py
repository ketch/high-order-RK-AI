"""Write the test tableaux to ../inputs/, run the tool on each (subprocess, black box), and compare with the
brute force of bf.py: verdict, first failing order, the reported tree (re-evaluated here: it must fail and have the
reported order), the exact residual (rational cases) or its approximate value at the root (number fields), the
exit status, and the candidate bound 1 + (s+P) + (s+P)(s+P-1)/2.
Usage: python3 run_compare.py [--prime]   (--prime: also run every case with PRIME = auto)"""
import os
import re
import subprocess
import sys
import time
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bf import Evaluator, parse_tree, order, gamma, tree_str, QQ   # noqa: E402
import cases as C                                                  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
TOOL = os.path.abspath(os.path.join(ROOT, '..', 'tools', 'spancheck', 'spancheck.py'))
INP = os.path.join(ROOT, 'inputs')

PASS_RE = re.compile(r'^\[(X|M)\] all rooted-tree conditions through order (\d+) hold over (.*?) \((\d+) candidates '
                     r'evaluated, (\d+) retained\)')
FAIL_RE = re.compile(r'^\[(X|M)\] first failure at order (\d+) over (.*): tree (\S+) \(order (\d+), gamma (\d+)\), '
                     r'b\.u\(t\) - 1/gamma\(t\) = (.*?)(?: \(about ([^)]*)\))? \((\d+) candidates evaluated\)$')
G_RE = re.compile(r'g = [^:]*: ([-0-9/*x^ +]+?)(?: \(|$)')


def parse_poly(sx):
    """'-2*x^0 + 1*x^2' -> monic coefficient list"""
    coeffs = {}
    for term in sx.replace(' - ', ' + -').split(' + '):
        term = term.strip()
        c, e = term.split('*x^')
        coeffs[int(e)] = F(c)
    d = max(coeffs)
    lst = [coeffs.get(k, F(0)) for k in range(d + 1)]
    return [x / lst[-1] for x in lst]


def run_tool(path, P, args):
    cmd = [sys.executable, TOOL, path, str(P)] + [str(a) for a in args]
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    return p.returncode, p.stdout, p.stderr, time.time() - t0


def brute(comp, P):
    E = Evaluator(comp['R'], comp['A'], comp['b'])
    q, fails, n = E.first_failure(P)
    return E, q, fails, n


def check_case(case, prime=False):
    path = os.path.join(INP, case['name'] + '.txt')
    if os.path.exists(path):
        with open(path) as f:
            if f.read() != case['text']:
                raise SystemExit('input file %s differs from the generated text; refusing to overwrite' % path)
    else:
        with open(path, 'x') as f:
            f.write(case['text'])
    P = case['P']
    args = case['args'] + (['auto'] if prime else [])
    rc, out, err, dt = run_tool(path, P, args)
    lines = [ln for ln in out.splitlines() if ln.startswith('[X]') or ln.startswith('[M]')]
    s = len(case['comps'][0]['b'])
    bound = 1 + (s + P) + (s + P) * (s + P - 1) // 2
    problems = []
    results = []
    bf_res = []
    for comp in case['comps']:
        E, q, fails, n = brute(comp, P)
        bf_res.append((comp, E, q, fails, n))
    # match tool lines to components
    if not lines:
        problems.append('no result line; rc=%d; stderr=%s' % (rc, err.strip()[-300:]))
    parsed = []
    for ln in lines:
        m = PASS_RE.match(ln)
        if m:
            parsed.append(dict(kind='pass', label=m.group(1), P=int(m.group(2)), over=m.group(3),
                               cand=int(m.group(4)), retained=int(m.group(5)), line=ln))
            continue
        m = FAIL_RE.match(ln)
        if m:
            parsed.append(dict(kind='fail', label=m.group(1), q=int(m.group(2)), over=m.group(3), tree=m.group(4),
                               torder=int(m.group(5)), tgamma=int(m.group(6)), resid=m.group(7), about=m.group(8),
                               cand=int(m.group(9)), line=ln))
            continue
        problems.append('unparsed line: ' + ln)
    # pairing: one component -> every line must agree with it; several components -> match by the printed g
    pairs = []
    if 'components_prime' in case and prime:
        bf_res = []
        for comp in case['components_prime']:
            E, q, fails, n = brute(comp, P)
            bf_res.append((comp, E, q, fails, n))
    if len(bf_res) == 1:
        pairs = [(r, bf_res[0]) for r in parsed]
    else:
        for r in parsed:
            mx = re.search(r'over F_(\d+) \(x -> (\d+)\)', r['line'])
            if mx:   # prime mode: the root r of m mod p belongs to the component whose factor f has f(r) = 0 mod p
                pp, rr = int(mx.group(1)), int(mx.group(2))
                def fmodp(f):
                    return sum(c.numerator * pow(c.denominator, -1, pp) * pow(rr, k, pp) for k, c in enumerate(f)) % pp
                match = [br for br in bf_res if fmodp(br[0]['R'].f) == 0]
                if len(match) != 1:
                    problems.append('root %d mod %d matches %d components' % (rr, pp, len(match)))
                    continue
                pairs.append((r, match[0]))
                continue
            if 'g = the squarefree part of m' in r['line']:
                # no split: the result is for the whole ring, i.e. for every component
                for br in bf_res:
                    pairs.append((r, br))
                continue
            mg = G_RE.search(r['line'])
            if not mg:
                problems.append('cannot find g in: ' + r['line'][:200])
                continue
            g = parse_poly(mg.group(1))
            match = [br for br in bf_res if list(br[0]['R'].f) == g]
            if len(match) != 1:
                problems.append('g = %s matches %d components' % (g, len(match)))
                continue
            pairs.append((r, match[0]))
        if {id(p[0]) for p in pairs} != {id(r) for r in parsed} or {id(p[1]) for p in pairs} != {id(b) for b in bf_res}:
            problems.append('%d tool results for %d components' % (len(pairs), len(bf_res)))
    any_fail_bf = any(br[2] is not None for br in bf_res)
    want_rc = 1 if any_fail_bf else 0
    if rc != want_rc:
        problems.append('exit status %d, brute force wants %d' % (rc, want_rc))
    for r, (comp, E, q, fails, n) in pairs:
        if r['cand'] > bound:
            problems.append('candidates %d > bound %d' % (r['cand'], bound))
        if r['kind'] == 'pass':
            if q is not None:
                problems.append('tool: pass through %d; brute force: first failure at %d (%s)' %
                                (r['P'], q, comp['label']))
            if r['retained'] > s + P:
                problems.append('retained %d > s + P' % r['retained'])
            results.append('pass(%s) bf=pass[%d trees]' % (comp['label'], n))
        else:
            t = parse_tree(r['tree'])
            res = E.residual(t)
            ok_tree = (not comp['R'].is_zero(res)) and order(t) == r['torder'] == r['q'] and gamma(t) == r['tgamma']
            if q != r['q']:
                problems.append('tool first failure %d, brute force %s (%s)' % (r['q'], q, comp['label']))
            if not ok_tree:
                problems.append('reported tree %s does not fail or has wrong order/gamma' % r['tree'])
            if comp['R'] is QQ and r['label'] == 'X':
                if F(r['resid']) != res:
                    problems.append('residual %s, brute force %s' % (r['resid'], res))
            elif r['about'] is not None and r['label'] == 'X' and getattr(comp['R'], 'point', None) is not None:
                approx = comp['R'].to_float(res)
                if abs(float(r['about']) - approx) > 1e-3 * abs(approx):
                    mid = None
                    mr_ = re.search(r'^root (\S+) (\S+)$', case['text'], re.M)
                    if mr_ and comp['R'].base is QQ:
                        xm = (F(mr_.group(1)) + F(mr_.group(2))) / 2
                        mid = float(sum(c * xm ** k for k, c in enumerate(res)))
                    problems.append('about %s, brute force %.4e at the root; brute-force residual at the midpoint '
                                    'of the root interval: %s' % (r['about'], approx,
                                                                  'n/a' if mid is None else '%.3e' % mid))
            results.append('fail@%d tree %s (%s) bf: fail@%s (%d of %d trees of order %s fail)' %
                           (r['q'], r['tree'], comp['label'], q, len(fails), len(fails) and
                            __import__('bf').A000081[q - 1], q))
    return dict(name=case['name'], P=P, args=args, rc=rc, problems=problems, results=results, time=dt,
                note=case['note'], out=out, err=err)


def main():
    prime = '--prime' in sys.argv
    allc, rng = C.build_cases()
    allc += C.build_field_cases(rng)
    allc += C.build_more_cases(rng)
    nbad = 0
    todo = []
    for case in allc:
        todo.append(case)
        # pass control: the same tableau at P = (first failing order of every component) - 1, when >= 1
        qs = [Evaluator(c['R'], c['A'], c['b']).first_failure(case['P'])[0] for c in case['comps']]
        if all(q is not None for q in qs) and min(qs) >= 2 and not case['args']:
            todo.append(dict(case, P=min(qs) - 1, note=case['note'] + ' [pass control at P = q-1]'))
    allc = todo
    for case in allc:
        r = check_case(case, prime)
        status = 'OK ' if not r['problems'] else 'BAD'
        nbad += bool(r['problems'])
        print('%s %-36s P=%-2d rc=%d %5.2fs | %s | %s' % (status, r['name'], r['P'], r['rc'], r['time'],
                                                         '; '.join(r['results']), r['note']))
        for pr in r['problems']:
            print('     PROBLEM: ' + pr)
        if r['problems']:
            print('     tool stdout: ' + r['out'].replace('\n', '\n     '))
            print('     tool stderr: ' + r['err'].replace('\n', '\n     '))
    print('cases: %d, with problems: %d' % (len(allc), nbad))


if __name__ == '__main__':
    main()
