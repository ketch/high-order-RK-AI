"""Verifier modulo a prime. Input: only the matrix A (n x n, integers mod P).  c = A 1 is computed here.
Stacked vectors (w(A,C)1 | coefficients of w(J,t)1) are closed degree by degree.  For each degree j it
gives rank of the stage part, rank of the stacked vectors (unique polynomials iff equal), pivots of E_j, F_j."""
import numpy as np

class Ech:
    """echelon basis with pivot = first nonzero position"""
    def __init__(s, N, P): s.P = P; s.R = np.zeros((0, N), np.int64); s.p = []
    def add(s, v):
        P = s.P; v = v % P
        for r, q in zip(s.R, s.p):          # sequential reduction; pivots are in order of insertion
            if v[q]: v = (v - v[q] * r) % P
        # rows are kept fully reduced at each other's pivots is not assumed: loop until stable
        while True:
            nz = np.flatnonzero(v)
            if len(nz) == 0: return None
            q = int(nz[0])
            if q in s.p: v = (v - v[q] * s.R[s.p.index(q)]) % P
            else: break
        v = v * pow(int(v[q]), -1, P) % P
        s.R = np.vstack([s.R, v]); s.p.append(q)
        return v

def matvec(A, v, P):
    # entries < 2^31: split to avoid overflow in the sums
    lo = v & 0xFFFF; hi = v >> 16
    return ((A @ lo) % P + ((A @ hi) % P) * 65536) % P     # n * 2^31 * 2^16 < 2^63 for n < 2^16

def analyze(A, P, kmax, pivots=False):
    A = np.array(A, np.int64) % P; n = A.shape[0]
    assert not np.triu(A).any(), "A not strictly lower triangular"
    c = A.sum(axis=1) % P
    L = kmax + 2
    inv = np.array([0] + [pow(i, -1, P) for i in range(1, L + 1)], np.int64)
    def opA(v):
        q = np.zeros(L, np.int64); q[1:] = v[n:][:-1] * inv[1:L] % P
        assert v[-1] == 0
        return np.concatenate([matvec(A, v[:n], P), q])
    def opC(v):
        q = np.zeros(L, np.int64); q[1:] = v[n:][:-1]
        return np.concatenate([c * v[:n] % P, q])
    st = Ech(n + L, P)                      # stacked: stage coordinates first
    one = np.zeros(n + L, np.int64); one[:n] = 1; one[n] = 1
    new = [st.add(one)]; out = []
    for j in range(kmax + 1):
        if j > 0:
            cand = [op(v) for v in new for op in (opA, opC)]
            new = [w for w in (st.add(v) for v in cand) if w is not None]
        bad = sum(q >= n for q in st.p)     # stacked vectors with stage part 0 and polynomial != 0
        rec = dict(j=j, rankX=len(st.p) - bad, rankStack=len(st.p), unique=(bad == 0))
        if pivots and bad == 0:
            pe = {q for q in st.p}
            # F_j: kernel of the polynomial part
            sw = Ech(n + L, P); pf = set()
            for v in st.R:
                w = sw.add(np.concatenate([v[n:], v[:n]]))
            pf = {q - L for q in sw.p if q >= L}
            assert pf <= pe and len(pe) - len(pf) == j + 1
            rec["pE"] = pe; rec["pF"] = pf
        out.append(rec)
    return c, out
