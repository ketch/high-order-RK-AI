"""Compare my msolve inputs (genc.py) with the author's (gen8.py, workstation ~/rk_rkn_o8/ms/NAME_PRIME.ms).

Usage: python3 cmpc.py AUTHOR_MS_DIR MY_MS_DIR QUEUE_FILES...
For every author file NAME_PRIME.ms whose NAME is in the queue files with mode 'lin', write my input for the same
(p, n, flags) at PRIME (MY_MS_DIR/NAME_PRIME.ms, if not yet there) and compare the two as sets of polynomials up to
nonzero scalars modulo PRIME.

Auxiliary unknowns (al, be, ga, de, lam, z1, z2, ...) enter linearly. They are compared up to renaming and rescaling:
a polynomial E_1 + sum_x x E_x is keyed by (E_1 up to scalar, multiset of E_x up to scalar); for matched pairs the
correspondence of auxiliary names and the scale factors lambda_x (author x = lambda_x * my x) must be consistent over the
whole system. Main variables (a*, c*, d*, b*) must agree by name.
Also checked for each author file: no parentheses, prime on line 2, every coefficient in [0, prime).
"""
import os
import re
import sys
from collections import Counter, defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genc

MAIN = re.compile(r'^[abcd]\d+(_\d+)?$')


def parse_ms(path):
    lines = open(path).read().split('\n')
    vars_ = lines[0].strip().split(',')
    prime = int(lines[1].strip())
    body = ''.join(lines[2:]).replace(' ', '')
    assert '(' not in body and ')' not in body, ('parenthesis', path)
    polys = [x for x in body.split(',') if x]
    out, maxc = [], 0
    for ptxt in polys:
        d = defaultdict(int)
        for term in re.findall(r'[+-]?[^+-]+', ptxt):
            sign = -1 if term.startswith('-') else 1
            cf, mon = sign, Counter()
            for f in term.lstrip('+-').split('*'):
                if re.fullmatch(r'\d+', f):
                    cf *= int(f)
                    maxc = max(maxc, int(f))
                else:
                    v, k = (f.split('^') + ['1'])[:2]
                    assert v in vars_, (v, path)
                    mon[v] += int(k)
            d[tuple(sorted(mon.items()))] = (d[tuple(sorted(mon.items()))] + cf) % prime
        d = {k: v for k, v in d.items() if v}
        if d:
            out.append(d)
    return out, vars_, prime, len(polys), maxc


def norm(d, prime):
    lead = max(d)
    inv = pow(d[lead], prime - 2, prime)
    return tuple(sorted((k, v * inv % prime) for k, v in d.items())), d[lead]


def split_aux(poly):
    """poly -> {aux name or '1': main-variable polynomial}; asserts auxiliaries enter linearly, never multiplied."""
    comp = defaultdict(dict)
    for mon, cf in poly.items():
        aux = [(v, k) for v, k in mon if not MAIN.match(v)]
        assert len(aux) <= 1 and all(k == 1 for _, k in aux), ('aux not linear', mon)
        key = aux[0][0] if aux else '1'
        comp[key][tuple((v, k) for v, k in mon if MAIN.match(v))] = cf
    return comp


def keyed(polys, prime):
    """list of (key, {auxname: (normalized E_x, leading coeff)})."""
    out = []
    for P in polys:
        comp = split_aux(P)
        info = {x: norm(E, prime) for x, E in comp.items()}
        key = (info['1'][0] if '1' in info else None,
               tuple(sorted(info[x][0] for x in info if x != '1')))
        out.append((key, info))
    return out


def compare(apath, mpath):
    A, avars, prime, na, maxc = parse_ms(apath)
    M, mvars, prime2, nm, _ = parse_ms(mpath)
    assert prime == prime2
    msgs = []
    amain = {v for v in avars if MAIN.match(v)}
    mmain = {v for v in mvars if MAIN.match(v)}
    if amain != mmain:
        msgs.append(f'main variables differ: only author {sorted(amain - mmain)}, only mine {sorted(mmain - amain)}')
    KA, KM = keyed(A, prime), keyed(M, prime)
    setA = Counter(k for k, _ in KA)
    setM = Counter(k for k, _ in KM)
    if set(setA) != set(setM):
        msgs.append(f'polynomial sets differ: only author {len(set(setA) - set(setM))}, only mine {len(set(setM) - set(setA))}')
    # consistency of auxiliary names and scales
    mine_by_key = {}
    for k, info in KM:
        mine_by_key.setdefault(k, info)
    namemap, scale = {}, {}
    for k, ainfo in KA:
        if k not in mine_by_key:
            continue
        minfo = mine_by_key[k]
        # pair components: '1' with '1'; aux with aux of equal normalized E
        mfree = {x: v for x, v in minfo.items() if x != '1'}
        if '1' in ainfo:
            alpha = ainfo['1'][1] * pow(minfo['1'][1], prime - 2, prime) % prime
        else:
            alpha = None
        for x, (Ex, lx) in ainfo.items():
            if x == '1':
                continue
            cands = [y for y, (Ey, _) in mfree.items() if Ey == Ex]
            if len(cands) != 1:
                msgs.append(f'ambiguous aux match for {x}: {cands}')
                continue
            y = cands[0]
            if namemap.setdefault(x, y) != y:
                msgs.append(f'aux {x} maps to {namemap[x]} and {y}')
            if alpha is not None:
                beta = lx * pow(mfree[y][1], prime - 2, prime) % prime
                lam = beta * pow(alpha, prime - 2, prime) % prime  # author's coefficient ratio for x vs '1'
                if scale.setdefault(x, lam) != lam:
                    msgs.append(f'aux {x}: inconsistent scale')
    if len(set(namemap.values())) != len(namemap):
        msgs.append('aux name map not injective')
    auxA = {v for v in avars if not MAIN.match(v)}
    if set(namemap) != auxA:
        msgs.append(f'unmatched author aux {sorted(auxA - set(namemap))}')
    if maxc >= prime:
        msgs.append(f'author coefficient {maxc} >= prime')
    ok = not msgs
    ren = {x: y for x, y in namemap.items() if x != y}
    sc = {x: v for x, v in scale.items() if v != 1}
    return ok, (f'p={prime} author {na} polys ({len(setA)} distinct up to scalar), mine {nm} ({len(setM)}); '
                f'{len(amain)} main vars, aux {sorted(auxA)}; renamed {ren}; rescaled {sorted(sc)} '
                + ('SAME' if ok else 'DIFFERENT: ' + '; '.join(msgs)))


def read_queues(files):
    q = {}
    for fn in files:
        for line in open(fn):
            x = line.split()
            if len(x) < 5:
                continue
            name, p, n, mode, flags = x[0], int(x[1]), int(x[2]), x[3], x[4]
            if name in q and q[name] != (p, n, mode, flags):
                raise ValueError(f'conflicting queue entries for {name}')
            q[name] = (p, n, mode, flags)
    return q


if __name__ == '__main__':
    adir, mdir = sys.argv[1], sys.argv[2]
    Q = read_queues(sys.argv[3:])
    files = sorted(f for f in os.listdir(adir) if re.fullmatch(r'.+_\d+\.ms', f))
    nsame = ndiff = nskip = 0
    for f in files:
        name, prime = re.fullmatch(r'(.+)_(\d+)\.ms', f).groups()
        prime = int(prime)
        if name not in Q:
            print(f'{f}: not in queue files, skipped')
            nskip += 1
            continue
        p, n, mode, flags = Q[name]
        gen = os.path.join(adir, f[:-3] + '.gen')
        if os.path.exists(gen):
            gflags = open(gen).read().split('flags')[-1].strip()
            if gflags != flags:
                print(f'{f}: WARNING .gen flags {gflags} differ from queue flags {flags}')
        if mode != 'lin':
            print(f'{f}: mode {mode}, skipped (my generator writes only the linear conditions)')
            nskip += 1
            continue
        mpath = os.path.join(mdir, f)
        if not os.path.exists(mpath):
            genc.write_ms(genc.System(p, n, flags), prime, mpath)
        ok, msg = compare(os.path.join(adir, f), mpath)
        print(f'{name} [{flags}] {msg}', flush=True)
        nsame += ok
        ndiff += not ok
    print(f'SUMMARY: {nsame} same, {ndiff} different, {nskip} skipped')
