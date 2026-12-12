"""Task 1: depth and least width of stored explicit methods of classical order >= 9.

Collects tableau files ('a i j value' / 'b i value', or the rkjit layout of search/solutions with one number per line),
determines the order from the '#' header (or the file name), and computes with sched.py:
  depth at tol = 0 and tol = 1e-40 (entries with |a_ij| <= tol treated as zero; stored tableaux carry 61-110 digits,
  so entries below 1e-40 are rounding noise of exact zeros), effective stages (dead stages removed, zero rows merged),
  W at the own depth, and W(D) for D = p..p+10 and depth..depth+10.
Writes survey.jsonl (one line per file). Usage: python3 survey.py [--quick]
"""
import sys, os, re, glob, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, HERE)
import sched as S

PATTERNS = ['search/solutions/*.txt',
            'realization/moderate/*/methods/*.txt',
            'realization/moderate/cert15/erk15_30_cert.txt',  # erk15_30_cert.txt removed 2026-12-12; see realization/cleanup/METHODS.md
            'realization/one_more/*/methods/*.txt',
            'realization/explicit33/methods/*.txt',
            'realization/diag32/methods/*.txt',
            'realization/nonlinear/build/methods/*.txt',
            'realization/parallel/methods/*.txt',
            'realization/parallel/extrap_picard/methods/*.txt',
            'realization/parallel/truncgbs_check/methods/*.txt',
            'realization/parallel/conjecture/methods/*.txt',
            'realization/checks/parallel_conj_a/methods/*.txt',
            'cgpt/exact-stage-gaps/*.txt', 'cgpt/*.txt', 'data/*.txt',
            'analysis/**/*order11*18*.txt']


def order_of(path, head):
    if re.search(r'linear order|caterpillar|lin_d|p\d+lin', head + os.path.basename(path)):
        lin = True
    else:
        lin = False
    m = re.search(r'classical order (\d+)', head) or re.search(r'order (\d+)', head)
    if m:
        return int(m.group(1)), lin
    b = os.path.basename(path)
    m = re.search(r'_p(\d+)', b) or re.search(r'erk(\d+)_', b) or re.search(r'^s(\d+)_\d+_', b)
    if m:
        return int(m.group(1)), lin
    return None, lin


def read_any(path):
    lines = open(path).read().splitlines()
    head = '\n'.join(l for l in lines if l.startswith('#'))
    body = [l for l in lines if l.strip() and not l.startswith('#')]
    if body and body[0].split()[0] in ('a', 'b'):
        s, A, b, h = S.read_tableau(path)
        return s, A, b, head
    # rkjit layout: strict lower part of A row by row, then b
    vals = [float(x) for x in body]
    m = re.search(r'(\d+)-stage', head) or re.search(r'^s(\d+)_', os.path.basename(path))
    s = int(m.group(1))
    assert len(vals) == s * (s - 1) // 2 + s, (path, len(vals), s)
    A = {}
    k = 0
    for i in range(1, s):
        for j in range(i):
            if vals[k] != 0.0:
                A.setdefault(i, {})[j] = vals[k]
            k += 1
    return s, A, vals[k:], head


def main():
    quick = '--quick' in sys.argv
    files = []
    for pat in PATTERNS:
        files += sorted(glob.glob(os.path.join(ROOT, pat), recursive=True))
    seen = set()
    out = open(os.path.join(HERE, 'survey.jsonl'), 'w')
    for f in files:
        rel = os.path.relpath(f, ROOT)
        if rel in seen:
            continue
        seen.add(rel)
        try:
            s, A, b, head = read_any(f)
        except Exception as x:
            print('SKIP', rel, str(x)[:100])
            continue
        p, lin = order_of(f, head)
        if p is None or p < 9 and 'parallel' not in rel:
            continue
        rec = dict(file=rel, p=p, linear=lin, s=s)
        for tol in (0.0, 1e-40):
            keep, P, info = S.graph(s, A, b, tol)
            lev = S.levels(P)
            rec['depth_tol%g' % tol] = max(lev) + 1
        keep, P, info = S.graph(s, A, b, 1e-40)
        lev = S.levels(P)
        d = max(lev) + 1
        rec.update(s_eff=len(P), depth=d, sizes=[lev.count(L) for L in range(d)], dead=info['dead_removed'],
                   zero_rows=info['zero_rows_merged'])
        Ds = sorted(set([d] + list(range(max(p, d), p + 11)) + list(range(d, d + (3 if quick else 11)))))
        W = {}
        t = time.time()
        for D in Ds:
            w, st, prof = S.min_width(P, D, time_limit=30)
            W[D] = (w, st)
        rec['W'] = W
        rec['sec'] = round(time.time() - t, 1)
        out.write(json.dumps(rec) + '\n')
        out.flush()
        print(rel, 'p', p, 's', s, 's_eff', len(P), 'depth', d, 'W(own)', W[d][0], rec['sec'], 's', flush=True)


if __name__ == '__main__':
    main()
