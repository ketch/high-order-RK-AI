"""blocks.py -- checker A: exact verification (over Q) of "first block of new stages followed by a down stage".

Own code (uses mycl.py of this folder only).  Usage:
  python3 -B blocks.py WFILE UFILE NODES [seed]
NODES = comma-separated rational nodes c_1..c_(n+1) of the block and the down stage (e.g. 0,1,1,3,3).
At step i the candidate space at node c_i is the f-part of {(f, g): f in E_c, S f = R g, g in M_(i-1) cap G_c}
(computed exactly); f_i is a random rational combination of it.  Steps 1..n must be new (R injective on M_i), step n+1
must be a down stage (f not in M_n, R f in R(M_n)).  Then W(n) = W cap ker f_1 .. f_n is compared with span(U).
For the down step the program reports dim(Cand cap (M_n + K)) and dim(Cand cap M_n) (exact): the down stage exists
iff the first is larger.  It also prints structural quantities used in h1_next Lemmas A, B and h1_t1 Section 2.
"""
import sys, random
from fractions import Fraction as Fr
import mycl as L

def fparts(sp_, Sb, c):
    M0, M1, n = sp_.pencil(Sb)
    rows = [[a + c * b for a, b in zip(r0, r1)] for r0, r1 in zip(M0, M1)]
    ker = L.nullspace(rows, n)
    return L.span_basis([v[:sp_.m] for v in ker], sp_.m), ker

def intersect(A, B, m):
    """basis of span(A) cap span(B)."""
    if not A or not B:
        return []
    # solve sum a_i A_i - sum b_j B_j = 0
    cols = len(A) + len(B)
    rows = [[A[i][k] for i in range(len(A))] + [-B[j][k] for j in range(len(B))] for k in range(m)]
    ker = L.nullspace(rows, cols)
    vecs = [[sum(v[i] * A[i][k] for i in range(len(A))) for k in range(m)] for v in ker]
    return L.span_basis(vecs, m) if vecs else []

def kernel_on_W(sp_, fs):
    """W cap ker of the functionals fs, as polynomials (vectors in the padded basis)."""
    rows = [sp_.R(f) for f in fs]          # each is a vector of values on the basis of W
    ker = L.nullspace(rows, sp_.x) if rows else [[Fr(int(i == j)) for i in range(sp_.x)] for j in range(sp_.x)]
    return [[sum(v[i] * sp_.Wv[i][k] for i in range(sp_.x)) for k in range(sp_.N)] for v in ker]

def run(wfile, ufile, nodes, seed=1, verbose=True):
    rng = random.Random(seed)
    sp_ = L.Space(L.rows_to_polys(L.load_rows(wfile)))
    U = [L.pad(p, sp_.N) for p in L.rows_to_polys(L.load_rows(ufile))]
    m, x = sp_.m, sp_.x
    out = dict(x=x, b=sp_.b, monomial=sp_.has_monomial())
    if verbose:
        print(wfile, 'x', x, 'b', sp_.b, 'm', m, 'monomial in W:', out['monomial'])
    n = len(nodes) - 1
    M = []
    ok = True
    Kb = L.nullspace(sp_.Rm, m)            # K = ker R (as m-vectors)
    for i, c in enumerate(nodes):
        cand, _ = fparts(sp_, M, c)
        if i < n:
            co = [Fr(rng.choice([i for i in range(-9, 10) if i != 0])) for _ in cand]
            f = [sum(a * v[k] for a, v in zip(co, cand)) for k in range(m)]
            newM = M + [f]
            r = L.rank([sp_.R(g) for g in newM], x)
            if verbose:
                print('  stage %d node %s: dim Cand %d, rank R(M_%d) = %d' % (i + 1, c, len(cand), i + 1, r))
            if r != i + 1:
                ok = False
                print('  FAIL: stage %d is not new' % (i + 1))
                break
            M = newM
        else:
            MK = L.span_basis(M + Kb, m)
            d1 = len(intersect(cand, MK, m))
            d0 = len(intersect(cand, M, m))
            out['down'] = (d1, d0)
            if verbose:
                print('  stage %d node %s: dim Cand %d, dim(Cand cap (M_n+K)) %d, dim(Cand cap M_n) %d -> down stage %s'
                      % (i + 1, c, len(cand), d1, d0, 'EXISTS' if d1 > d0 else 'does not exist'))
            if d1 <= d0:
                ok = False
            else:
                # pick a down functional explicitly
                CK = intersect(cand, MK, m)
                f5 = None
                for v in CK:
                    if L.rank(M + [v], m) == len(M) + 1:
                        f5 = v
                        break
                M = M + [f5]
    out['ok'] = ok
    if not ok:
        return out, sp_, M, U
    Wn = kernel_on_W(sp_, M[:n])
    same = L.rank(Wn, sp_.N) == len(U) == L.rank(Wn + U, sp_.N)
    out['Wn_eq_U'] = same
    if verbose:
        print('  dim W(n) = %d, equals span(U): %s' % (len(Wn), same))
    return out, sp_, M, U

if __name__ == '__main__':
    wf, uf, nd = sys.argv[1:4]
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    nodes = [Fr(s) for s in nd.split(',')]
    out, *_ = run(wf, uf, nodes, seed)
    print('  RESULT', out)
