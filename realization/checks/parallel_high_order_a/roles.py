"""Check A: build plain-pipeline methods with the author's code (pipe.py, imported unchanged) and record the role of
every stage (generation, pool / layer j / single / evaluation; second system: layer j of the linear pipeline), then
test, on the pattern of nonzero residues modulo P:
 (T1) level form of the support statement: in generation (q, K), every stage of the j-th layer has
      level <= (largest pool level) + j; and the depth <= lam(n) + e + r_e + 3 (NOTES 3.2) with lam(n) = largest
      level of the dense output support (computed as: largest level of the first part's stages that the endpoint
      evaluation rows use);
 (T2) role form: each layer-j stage depends directly only on stage 1, earlier generations, the pool, layers < j of
      its generation, and single (cut_down) stages of earlier generations; violations are counted by role
      (information only: the builds choose least-level rows, not the rows of the proof).
Usage: python3 roles.py AUTHOR_HIGH_ORDER_DIR p [p ...]  (one JSON line per p)."""
import sys, os, json, time, math
HO = os.path.abspath(sys.argv[1])
sys.path.insert(0, HO)
import numpy as np
import pipe                      # author's code; imports nldepth, which patches NL.stage
import nl
from nl import NL, P

ROLE = {}                        # id(NL object) -> list of roles, one per stage (index = stage number)
CUR = {}                         # id -> current role tag


def tag(s):
    return CUR.get(id(s), ('?',))


_stage = NL.stage


def stage(s, *a, **k):
    L = ROLE.setdefault(id(s), [('stage1',)])
    r = _stage(s, *a, **k)
    L.append(tag(s))
    assert len(L) == s.n, (len(L), s.n)
    return r


NL.stage = stage
_spaces = NL.spaces


def spaces(s, q, K):
    s._gen = getattr(s, '_gen', -1) + 1
    s._lay = 0
    s._qK = (q, K)
    CUR[id(s)] = ('pool', s._gen)
    return _spaces(s, q, K)


NL.spaces = spaces
_layer = NL.layer


def layer(s, *a, **k):
    if not hasattr(s, '_gen'):          # second (linear) system: no spaces() call
        s._gen, s._lay = 'lin', 0
    s._lay += 1
    CUR[id(s)] = ('layer', s._gen, s._lay)
    r = _layer(s, *a, **k)
    CUR[id(s)] = ('after', s._gen, s._lay)
    return r


NL.layer = layer
_single = nl.single


def single(s, *a, **k):
    CUR[id(s)] = ('single', getattr(s, '_gen', 'lin'), getattr(s, '_lay', 0))
    return _single(s, *a, **k)


nl.single = single
_evaluation = NL.evaluation


def evaluation(s, x, o):
    old = CUR.get(id(s))
    if old is None or old[0] != 'pool':
        CUR[id(s)] = ('eval_end', getattr(s, '_gen', -1))
    r = _evaluation(s, x, o)
    if old is not None:
        CUR[id(s)] = old
    return r


NL.evaluation = evaluation

# capture the first-part and second-part NL objects
_first = pipe.first_part
HOLD = {}


def first_part(*a, **k):
    s, good = _first(*a, **k)
    HOLD['s1'] = s
    return s, good


pipe.first_part = first_part
_second = pipe.second_part


def second_part(e, I=0, cap=4000):
    f = _second(e, I, cap)

    def g(psi, seed, nodes):
        out = f(psi, seed, nodes)
        # the NL object of the second system is the most recent one with gen 'lin'
        return out
    return g


def levels(A):
    s = len(A)
    lev = [0] * s
    for i in range(s):
        nz = np.nonzero(A[i, :i] % P)[0]
        lev[i] = max((lev[j] + 1 for j in nz), default=0)
    return lev


def r_(i):
    r = 0
    while r * (r + 1) // 2 < i:
        r += 1
    return r


def run(p):
    ROLE.clear(); CUR.clear(); HOLD.clear()
    n = (p - 1) // 2
    e = p - n - 2
    gens = pipe.doubling_gens(n, 'double')
    A, w, info = pipe.method(p, gens, n=n)
    s1 = HOLD['s1']
    N = s1.n
    roles1 = ROLE[id(s1)]
    assert len(roles1) == N
    # second system object: the NL objects with linear=True; take the one whose role list length matches
    T = len(A)
    lin = [L for k, L in ROLE.items() if k != id(s1)]
    lev = levels(A)
    d = max(lev) + 1
    # T1 in the first part
    viol1 = []
    pool_lev = {}
    for i in range(N):
        r = roles1[i]
        if r[0] == 'pool':
            pool_lev[r[1]] = max(pool_lev.get(r[1], 0), lev[i])
    lay_max = {}
    for i in range(N):
        r = roles1[i]
        if r[0] == 'layer':
            g, j = r[1], r[2]
            lay_max[(g, j)] = max(lay_max.get((g, j), 0), lev[i])
            if lev[i] > pool_lev[g] + j:
                viol1.append((i, r, lev[i], pool_lev[g] + j))
    # T2 role form
    viol2 = {}
    for i in range(N):
        r = roles1[i]
        if r[0] != 'layer':
            continue
        g, j = r[1], r[2]
        for u in np.nonzero(A[i, :i] % P)[0]:
            ru = roles1[u]
            ok = (ru[0] == 'stage1' or (isinstance(ru[1], int) and ru[1] < g and ru[0] in ('pool', 'layer', 'single', 'eval_end'))
                  or (ru[1] == g and ru[0] == 'pool') or (ru[1] == g and ru[0] == 'layer' and ru[2] < j))
            if not ok:
                key = '%s(gen %s, after layer %s) -> layer %d' % (ru[0], ru[1], ru[2] if len(ru) > 2 else '-', j) \
                    if ru[0] != 'layer' else 'layer %d -> layer %d (same gen %s)' % (ru[2], j, ru[1] == g)
                viol2[key] = viol2.get(key, 0) + 1
    # lam(n): largest level among first-part stages used by the endpoint evaluation rows (rows N.. of A)
    used = set()
    for i in range(N, T):
        for u in np.nonzero(A[i, :N] % P)[0]:
            used.add(int(u))
    lam_n = max(lev[u] for u in used)
    bound = lam_n + e + r_(e) + 3 if e else lam_n + 3
    # second system: A rows cap..T-1 are the reflected At stages n2-1, ..., 0
    n2 = T - (N + n)
    cand = [L for L in lin if len(L) == n2]
    lin_roles = cand[-1] if cand else None
    ev_lev = max(lev[i] for i in range(N, N + n))
    sec = {}
    if lin_roles is not None:
        for a in range(n2):
            r = lin_roles[n2 - 1 - a]
            key = r[0] + ('%s' % r[2] if r[0] in ('layer', 'single') else '')
            sec[key] = max(sec.get(key, 0), lev[N + n + a] - ev_lev)
    o = [series_order(A, w, p, sd) for sd in (1, 2)]
    return dict(p=p, n=n, e=e, gens=gens, stages=T, depth=d, lam_n=lam_n, depth_bound_3_2=bound,
                pool_levels=pool_lev, T1_violations=viol1[:5], n_T1_viol=len(viol1), T2_role_violations=viol2,
                series=o, eval_level=ev_lev, second_rel_levels=sec, n2=n2)


from series import series_order
if __name__ == '__main__':
    for p in map(int, sys.argv[2:]):
        t = time.time()
        out = run(p)
        print(json.dumps(out), flush=True)
