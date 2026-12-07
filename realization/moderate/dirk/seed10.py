"""D. K. Zhang's 11-stage DIRK method of order 10 (real algebraic), from his exact coefficient file
ai-generated/research/causal-profile-reduction/dirk-order10-eleven-real-coefficients.json (data, stored in data/)."""
import json, os, numpy as np, mpmath as mp
FN = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data/zhang_dirk10_11.json')
def load():
    d = json.load(open(FN)); q = lambda t: mp.mpf(int(t[0]))/int(t[1])
    P = lambda co, x: sum((c*x**i for i, c in enumerate(co)), mp.mpf(0))
    def root(co, br):
        lo, hi = mp.mpf(br[0]), mp.mpf(br[1]); assert P(co, lo)*P(co, hi) < 0
        return mp.findroot(lambda x: P(co, x), (lo, hi), solver='anderson', tol=mp.mpf(10)**(-2*mp.mp.dps+10), verify=True)
    br = d['real_roots_open_decimal_brackets']; k = root([q(t) for t in d['mod_k']], br['k'])
    in_k = lambda a: P([q(t) for t in a], k); r8 = root([in_k(a) for a in d['mod_r8']], br['r8'])
    in_8 = lambda a: P([in_k(t) for t in a], r8); r9 = root([in_8(a) for a in d['mod_r9']], br['r9']); val = lambda a: P([in_8(t) for t in a], r9)
    s = 11; A = np.empty((s, s), dtype=object); A.fill(mp.mpf(0))
    for i, r in enumerate(d['matrix_lower_triangular']):
        for j, a in enumerate(r): A[i, j] = val(a)
    return A, np.array([val(a) for a in d['weights']], dtype=object)
if __name__ == '__main__':
    from trees import max_defect
    mp.mp.dps = 60; A, b = load(); print('c', [mp.nstr(v, 6) for v in A.sum(1)]); print('b', [mp.nstr(v, 6) for v in b])
    print('order by order, largest defect over all trees:', ['%.0e' % v for v in max_defect(A, b, 11)])
