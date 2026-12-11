"""Pareto table: least known width W at depth D = p + Delta, by source, with the counting lower bound.

Sources:
  LB    ceil((S_lb(p) - 1)/(D - 1)), S_lb = proved lower bound on stages (figures/lower_bounds.txt; small p from
        stage_bounds.md); [P] (counting bound of ../README.md with D steps).
  GBS   extrapolation: GBS(2,..,p') for even p' >= p, odd-step GBS(1,3,..,p') for odd p' >= p, both with p' <= D;
        W = ceil(r^2/(D-1)) resp. ceil(r(r-1)/(D-1)) ([P], ../extrap_picard/NOTES.md, trade-off paragraph).
  stored  the best W(D) over stored methods of classical order >= p (survey.jsonl; a method of order p' > p has
        order p), computed exactly (sched.py).
  pipe  the depth-oriented pipeline construction (scan*.jsonl; [M]: built modulo a prime, order tested by power series
        modulo the prime; the dependency graph modulo P is a lower bound for the depth of the rational method, see NOTES).
Usage: python3 pareto.py [scan files...]
"""
import sys, os, json, glob, re, math
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
SMALL = {1: 1, 2: 2, 3: 3, 4: 4, 5: 6, 6: 7, 7: 9, 8: 11, 9: 13, 10: 15, 11: 17}


def s_lb():
    S = dict(SMALL)
    for l in open(os.path.join(ROOT, 'figures', 'lower_bounds.txt')):
        if l.startswith('#') or not l.strip():
            continue
        p, s = map(int, l.split()[:2])
        S[p] = s
    return S


SLB = s_lb()


def lb(p, D):
    return max(1, -(-(SLB[p] - 1) // (D - 1)))


def gbs(p, D):
    best = None
    for q in range(p, D + 1):
        if q % 2 == 0:
            r = q // 2
            w = -(-r * r // (D - 1))
            src = 'GBS(2..%d), %d st.' % (q, r * r + 1)
        else:
            r = (q + 1) // 2
            if r < 2:
                continue
            w = -(-(r * (r - 1)) // (D - 1))
            src = 'oddGBS(1..%d), %d st.' % (q, r * (r - 1) + 1)
        if best is None or w < best[0]:
            best = (w, src)
    return best


def order_from_name(rec):
    b = os.path.basename(rec['file'])
    m = re.search(r'_p(\d+)_', b)
    return int(m.group(1)) if m else rec['p']


def load_survey():
    out = []
    for l in open(os.path.join(HERE, 'survey.jsonl')):
        r = json.loads(l)
        if r['linear']:
            continue
        r['p'] = order_from_name(r)
        out.append(r)
    return out


def load_scan(files):
    out = []
    for f in files:
        for l in open(f):
            r = json.loads(l)
            if 'error' in r:
                continue
            if r['series_order'] != [r['p'], r['p']]:
                print('ORDER MISMATCH', r['p'], r['series_order'], file=sys.stderr)
                continue
            out.append(r)
    return out


def best_from(recs, p, D, key):
    """least W at D over the records of order >= p; W(D) <= W(D') for D' <= D (a schedule in D' steps is one in D
    steps), so the value at D is the minimum over the computed D' <= D."""
    c = []
    for r in recs:
        if r['p'] < p:
            continue
        ws = [v[0] for k, v in r['W'].items() if int(k) <= D and v[0] is not None]
        if ws:
            c.append((min(ws), r.get('s_eff', r.get('stages')), key(r)))
    return min(c) if c else None


if __name__ == '__main__':
    files = sys.argv[1:] or sorted(glob.glob(os.path.join(HERE, 'scan', '*.jsonl')))
    sv = load_survey()
    sc = load_scan(files)
    deltas = [0, 1, 2, 3, 4, 6, 8, 10, 15, 20, 30, 40]
    ps = sorted(set(r['p'] for r in sc) | set(range(9, 34)))
    print('| p | source | ' + ' | '.join('D=p+%d' % d for d in deltas) + ' |')
    print('|---|---|' + '---|' * len(deltas))
    for p in ps:
        if p not in SLB:
            continue
        rows = {'LB': [], 'GBS': [], 'stored': [], 'pipe': []}
        for d in deltas:
            D = p + d
            rows['LB'].append(str(lb(p, D)))
            g = gbs(p, D)
            rows['GBS'].append(str(g[0]))
            s = best_from(sv, p, D, lambda r: os.path.basename(r['file']))
            rows['stored'].append(str(s[0]) if s else '-')
            q = best_from(sc, p, D, lambda r: 'n=%d %s s=%d' % (r['n'], r['mode'], r['stages']))
            rows['pipe'].append(str(q[0]) if q else '-')
        for k in ('LB', 'GBS', 'stored', 'pipe'):
            print('| %d | %s | ' % (p, k) + ' | '.join(rows[k]) + ' |')


def compact(files, deltas=(0, 2, 4, 6, 8, 10, 15, 20, 30, 40), ps=None):
    """one row per p: best W (source letter) and LB at D = p + delta. G = GBS family, S = stored method,
    T = pipeline (this note). '*' marks a pipeline value strictly below the GBS family and the stored methods."""
    sv = load_survey()
    sc = load_scan(files)
    ps = ps or sorted(set(r['p'] for r in sc) | set(range(9, 34)))
    lines = ['| p | S_lb | ' + ' | '.join('D=p+%d' % d for d in deltas) + ' |', '|---|---|' + '---|' * len(deltas)]
    for p in ps:
        if p not in SLB:
            continue
        cells = []
        for d in deltas:
            D = p + d
            g = gbs(p, D)[0]
            s = best_from(sv, p, D, lambda r: os.path.basename(r['file']))
            q = best_from(sc, p, D, lambda r: r['n'])
            c = [(g, 'G')]
            if s:
                c.append((s[0], 'S'))
            if q:
                c.append((q[0], 'T'))
            w = min(x[0] for x in c)
            src = ''.join(sorted(set(k for x, k in c if x == w)))
            star = '*' if q and q[0] < min([g] + ([s[0]] if s else [])) else ''
            cells.append('%d%s %s / %d' % (w, star, src, lb(p, D)))
        lines.append('| %d | %d | ' % (p, SLB[p]) + ' | '.join(cells) + ' |')
    return '\n'.join(lines)
