"""verify_sys.py (check B of constants_diag, Diagnostic 2): own verifier for the one-end systems (A, C = diag(nodes), eta) modulo P
stored in constants_diag/res2/*.json.  Written from the definition (growth_measure/NOTES.md Section 1): the system is admissible at k
if every linear relation among the columns w(A,C) eta, |w| <= k, holds for the polynomials w(J,t) 1.  Method: the stacked space
S_j = span{(w(A,C) eta, w(J,t) 1) : |w| <= j}, built degree by degree (S_j = S_(j-1) + (A+J) D + (C+t) D, D = vectors added at
degree j-1), in row echelon form modulo P with the column coordinates first.  A basis vector with its pivot among the polynomial
coordinates is a stacked element with column 0 and polynomial != 0, i.e. a failure of admissibility.  dim E_j = number of pivots
among the column coordinates; d_j = dim E_j - (j+1) (valid under admissibility, where S_j -> P_j is onto).
Checks: A strictly lower triangular, entries and nodes in [0, P); A eta = C eta; dim E_k = n; admissible at every j <= k;
the stored d-sequence equals the computed one; stages and d_k as stored.
usage: python3 verify_sys.py FILE.json ...   (negative control: --perturb changes one entry of A and expects a failure)"""
import sys, json, time
import numpy as np

def inv(a, P): return pow(int(a), P - 2, P)

def check(path, perturb=False):
    t0 = time.time()
    D = json.load(open(path)); P = int(D['P']); k = int(D['k'])
    A = np.array([[int(x) % P for x in row] for row in D['A']], dtype=object)
    n = A.shape[0]
    c = [int(x) % P for x in D['nodes']]; eta = [int(x) % P for x in D['eta']]
    assert len(c) == n and len(eta) == n
    lower = all(A[i, j] == 0 for i in range(n) for j in range(i, n))
    if perturb:                                   # negative control: change one node (the system should fail some check)
        c[n // 2] = (c[n // 2] + 1) % P
    Ai = np.array(A, dtype=np.int64)
    eta_v = np.array(eta, dtype=np.int64); c_v = np.array(c, dtype=np.int64)
    Aeta = np.array([sum(int(A[i, j]) * eta[j] for j in range(n)) % P for i in range(n)], dtype=np.int64)
    aec = bool(np.all(Aeta == (c_v * eta_v) % P))
    L = n + k + 1
    invs = np.array([0] + [inv(i, P) for i in range(1, k + 2)], dtype=np.int64)   # invs[i] = 1/i
    def opA(v):
        x = v[:n]; out = np.zeros(L, dtype=np.int64)
        # A x mod P without overflow: split x into 16-bit halves
        out[:n] = matvec(Ai, x, P)
        pc = v[n:]; nq = np.zeros(k + 1, dtype=np.int64)
        nq[1:] = (pc[:-1] * invs[1:k + 1]) % P        # J t^i = t^(i+1)/(i+1)
        out[n:] = nq; return out
    def opC(v):
        out = np.zeros(L, dtype=np.int64); out[:n] = (c_v * v[:n]) % P
        nq = np.zeros(k + 1, dtype=np.int64); nq[1:] = v[n:-1]; out[n:] = nq; return out
    basis = {}                                     # pivot -> normalized vector
    def insert(v):
        v = v % P
        for pv in sorted(basis):
            if v[pv]: v = (v - v[pv] * basis[pv]) % P
        nz = np.nonzero(v)[0]
        if len(nz) == 0: return None
        pv = int(nz[0]); v = (v * inv(v[pv], P)) % P; basis[pv] = v; return v
    start = np.zeros(L, dtype=np.int64); start[:n] = eta_v; start[n] = 1
    new = [insert(start)]; dims = []; bad_deg = None
    for j in range(0, k + 1):
        if j > 0:
            nxt = []
            for v in new:
                for w in (opA(v), opC(v)):
                    r = insert(w)
                    if r is not None: nxt.append(r)
            new = nxt
        colp = sum(1 for pv in basis if pv < n); polp = sum(1 for pv in basis if pv >= n)
        if polp and bad_deg is None: bad_deg = j
        dims.append(colp)
    dE = dims[k]; adm = bad_deg is None
    d = [dims[j] - (j + 1) for j in range(k + 1)]
    res = dict(file=path.split('/')[-1], n=n, k=k, lower=lower, Aeta_eq_Ceta=aec, dimE_k=dE, dimE_eq_n=(dE == n), admissible=adm,
               first_nonadmissible_degree=bad_deg, d_matches=(d == list(D['d'])), stages_matches=(D['stages'] == n),
               d_k=d[k], time=round(time.time() - t0, 1))
    return res

def matvec(Ai, x, P):
    # exact (A x) mod P with int64: split x into 16-bit pieces so that each partial sum of products stays below 2^63
    # entries of A < 2^31, pieces < 2^16: product < 2^47; n <= 2^15 terms keeps the sum below 2^62.
    lo = x & 0xFFFF; hi = x >> 16
    r_lo = (Ai @ lo) % P; r_hi = (Ai @ hi) % P
    return (r_lo + (r_hi * 65536) % P) % P

def collocation_control(m, P=2147483579):
    """positive/negative control: collocation with m distinct nodes (A_ij = integral of the Lagrange basis l_j over [0, c_i]), eta = 1.
    Exact on polynomials of degree <= m-1, so admissible at k = m-1 with dim E = m (d = 0); at k = m, A J-exactness fails."""
    from fractions import Fraction as Fr
    import tempfile, os
    cs = [Fr(i, m + 1) for i in range(1, m + 1)]
    def lag_int(j, x):            # integral_0^x l_j
        coef = [Fr(1)]
        for i in range(m):
            if i == j: continue
            coef = [Fr(0)] + coef
            for a in range(len(coef) - 1): coef[a] -= cs[i] * coef[a + 1]
            den = cs[j] - cs[i]; coef = [q / den for q in coef]
        return sum(q * x**(a + 1) / (a + 1) for a, q in enumerate(coef))
    red = lambda q: q.numerator % P * pow(q.denominator % P, P - 2, P) % P
    A = [[red(lag_int(j, cs[i])) for j in range(m)] for i in range(m)]
    out = []
    for k in (m - 1, m):
        D = dict(P=P, k=k, A=A, nodes=[red(x) for x in cs], eta=[1]*m, d=[0]*(k + 1), stages=m)
        fn = tempfile.mktemp(suffix='.json'); json.dump(D, open(fn, 'w')); r = check(fn); os.remove(fn); out.append(r)
    return out

if __name__ == '__main__':
    args = sys.argv[1:]
    if '--control' in args:
        for r in collocation_control(7): print(json.dumps(r))
        sys.exit(0)
    pert = '--perturb' in args; args = [a for a in args if a != '--perturb']
    for f in args:
        print(json.dumps(check(f, pert)), flush=True)
