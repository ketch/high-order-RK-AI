"""Exact blocks of a one-end system (A, C, eta) and a test of Lemma D, with its proof steps. Check B of block_count.

Own code (no import of the author's programs).  Definitions used (realization/superlinear/step_two/NOTES.md Section 1,
growth13/NOTES.md Section 0, growth_measure/NOTES.md Section 1):
  E_j = span of the pairs (w eta, w(J,t)1), |w| <= j (A <-> J = integral from 0, C <-> t).
  F_j = {f : (f, 0) in E_j};  stage order h_s = largest j such that s is not a pivot (leading position) of F_j.
  U_j(s) = polynomials of the elements of E_j whose column vanishes at stages 0..s.
The dimensions are computed by a rank formula (admissibility: the column map is injective on E_j):
  dim U_j(s) = (dim E_j - rank Col_j[:, 0..s]) - (dim F_j - rank F_j[:, 0..s]).
At level k: x = dim U_k, kappa = dim U_(k+1) - x - 1; alpha/beta/rho = h_s = k / k+1 / >= k+2; new = cuts U_k,
down = cuts U_(k+1) only.  dim X(s) is computed directly: (number of stages 1..s with h >= k) - (k - x(s)).
Exact block = maximal run of stages (with h >= k) without alpha, beta or down stage; q = number of new stages.
e_exact = dim(W_b cap <e_1>) = 1 iff every polynomial of U_(k+1)(b) has zero coefficient of t (W_b = annihilator side).
Proof steps of Lemma D checked on Q* = U_k(a)/U_k(b) = U_(k+1)(a)/U_(k+1)(b) with the maps J, t (transposes of S, tau):
  J^2 = 0, tJ = Jt, t diagonalizable with eigenvalue multiset = nodes of the new stages of the block,
  rank(J on ker(t - c)) <= floor(m_c/2), dim ker J <= kappa + e_exact; and Lemma D itself, q <= kappa + e + pairs.
"""
import sys
import json
import time
from fractions import Fraction
from collections import Counter
import numpy as np
import la

P_DEFAULT = 2147483579


def load(path, field=None):
    sys.set_int_max_str_digits(0)
    d = json.load(open(path))
    K = int(d['k'])
    if 'NU' in d:
        P = int(d['P'])
        F = field or la.Fp(P)
        if isinstance(F, la.Qf):
            raise ValueError("mod-P data cannot be read over Q")
        if F.p != P:
            raise ValueError("prime of the file differs")
        A = F.arr(d['A'])
        c = F.vec(d['nodes'])
        eta = F.vec(d['eta'])
    else:
        if d.get('field', 'Q') != 'Q':
            raise ValueError("number-field system")
        F = field or la.Qf()
        A = F.arr(d['A'])
        c = F.vec(d['c'])
        eta = F.vec(d['eta'])
    n = len(eta)
    if A.shape != (n, n):
        raise ValueError("shape")
    orders = [int(v) for v in d['orders']]
    return d, F, K, A, c, eta, orders


class System:
    def __init__(self, F, K, A, c, eta):
        self.F, self.K, self.A, self.c, self.eta = F, K, A, c, eta
        self.n = len(eta)
        self.L = K + 1                      # polynomial coefficients t^0..t^K
        self.levels = []                    # per j: dict(B, dimE, F rows, rank profiles)
        self.cache = {}
        self._build()

    def J(self, Pm):
        F = self.F
        out = F.zeros(Pm.shape)
        for i in range(Pm.shape[1] - 1):
            out[:, i + 1] = F.red(Pm[:, i] * F.inv(i + 1))
        if not F.iszero(Pm[:, -1]):
            raise RuntimeError("degree overflow in J")
        return out

    def T(self, Pm):
        F = self.F
        out = F.zeros(Pm.shape)
        out[:, 1:] = Pm[:, :-1]
        if not F.iszero(Pm[:, -1]):
            raise RuntimeError("degree overflow in t")
        return out

    def _build(self):
        F, n, L = self.F, self.n, self.L
        row = F.zeros((1, n + L))
        row[0, :n] = self.eta
        row[0, n] = F.conv(1)
        B = la.basis(F, row)
        cdiag = self.c
        for j in range(self.K + 1):
            if j > 0:
                Col, Pol = B[:, :n], B[:, n:]
                ACol = F.matmul(Col, self.A.T)
                CCol = F.red(Col * cdiag[None, :])
                new = np.concatenate([B,
                                      np.concatenate([ACol, self.J(Pol)], axis=1),
                                      np.concatenate([CCol, self.T(Pol)], axis=1)], axis=0)
                B = la.basis(F, new)
            Col, Pol = B[:, :n], B[:, n:]
            dimE = B.shape[0]
            Rc, pivc = F.rref(Col)
            if len(pivc) != dimE:
                raise RuntimeError(f"level {j}: not admissible (element with zero column and nonzero polynomial)")
            if not F.iszero(Pol[:, j + 1:]):
                raise RuntimeError(f"level {j}: degree > j")
            if la.rank(F, Pol[:, :j + 1]) != j + 1:
                raise RuntimeError(f"level {j}: polynomials do not span P_{j}")
            # F_j: elements with zero polynomial
            Rp, pivp = F.rref(np.concatenate([Pol, Col], axis=1))
            frows = [i for i in range(len(pivp)) if pivp[i] >= L]
            Fj = Rp[frows, L:] if frows else F.zeros((0, n))
            if Fj.shape[0]:
                _, pivf = F.rref(Fj)
            else:
                pivf = []
            # prefix ranks: rank(M[:, :m]) = number of pivot columns < m
            rc = np.zeros(n + 1, dtype=np.int64)
            rf = np.zeros(n + 1, dtype=np.int64)
            for pc in pivc:
                rc[pc + 1:] += 1
            for pf in pivf:
                rf[pf + 1:] += 1
            dimF = Fj.shape[0]
            # dimU[m] = dim U_j after stages 0..m-1 (m = 0: before any stage)
            dimU = [(dimE - int(rc[m])) - (dimF - int(rf[m])) for m in range(n + 1)]
            if dimU[0] != j + 1:
                raise RuntimeError(f"level {j}: dim U_j before stage 0 = {dimU[0]} != {j + 1}")
            if dimU[n] != 0:
                raise RuntimeError(f"level {j}: U_j not killed (dim {dimU[n]})")
            self.levels.append(dict(B=B, dimE=dimE, dimF=dimF, pivF=set(int(v) for v in pivf), dimU=dimU))
        self.h = []
        for s in range(n):
            hs = -1
            for j in range(self.K + 1):
                if s not in self.levels[j]['pivF']:
                    hs = j
            # monotonicity: once a pivot, a pivot at all higher levels
            for j in range(self.K + 1):
                if (s in self.levels[j]['pivF']) != (j > hs):
                    raise RuntimeError("pivot sets not monotone")
            self.h.append(hs)

    def xdim(self, j, s):
        """dim U_j after stages 0..s."""
        return self.levels[j]['dimU'][s + 1]

    def Ubasis(self, j, s):
        """Basis (rows, polynomial coefficients t^0..t^K) of U_j after stages 0..s (s = -1: before any stage)."""
        key = (j, s)
        if key in self.cache:
            return self.cache[key]
        F, n = self.F, self.n
        B = self.levels[j]['B']
        m = s + 1
        M = np.concatenate([B[:, :m], B[:, n:]], axis=1)
        R, piv = F.rref(M)
        rows = [i for i in range(len(piv)) if piv[i] >= m]
        U = R[rows, m:] if rows else F.zeros((0, self.L))
        if U.shape[0] != self.xdim(j, s) if s >= 0 else U.shape[0] != j + 1:
            raise RuntimeError("basis dimension differs from the rank formula")
        self.cache[key] = U
        return U


def level_events(S, k):
    """Events at level k: list of (s, typ, eff, kappa, dimX, x)."""
    F, n, h = S.F, S.n, S.h
    x0, u0 = S.xdim(k, 0), S.xdim(k + 1, 0)
    if (x0, u0) != (k, k + 1):
        raise RuntimeError(f"level {k}: stage 0 does not cut the constants only ({x0}, {u0})")
    ev = []
    seen_flag = False
    vis = 0
    for s in range(1, n):
        dk = S.xdim(k, s - 1) - S.xdim(k, s)
        dk1 = S.xdim(k + 1, s - 1) - S.xdim(k + 1, s)
        if dk not in (0, 1) or dk1 not in (0, 1):
            raise RuntimeError("drop > 1")
        if h[s] < k:
            if dk or dk1:
                raise RuntimeError(f"level {k}: invisible stage {s} cuts")
            continue
        vis += 1
        if h[s] == k:
            typ = 'A'
            if dk1:
                raise RuntimeError(f"level {k}: alpha {s} cuts U_(k+1)")
            eff = '+' if dk else 'o'
        else:
            typ = 'B' if h[s] == k + 1 else 'r'
            if dk and not dk1:
                raise RuntimeError(f"level {k}: stage {s} cuts U_k but not U_(k+1)")
            eff = '+' if dk else ('d' if dk1 else '0')
        if eff in 'od':
            seen_flag = True
        x = S.xdim(k, s)
        u1 = S.xdim(k + 1, s)
        kap = u1 - x - 1
        dX = vis - (k - x)
        if dX < 0:
            raise RuntimeError("dim X < 0")
        if (dX > 0) != seen_flag:
            raise RuntimeError(f"level {k} stage {s}: X != 0 is {dX > 0}, rule says {seen_flag}")
        if x > 0 and kap < 0:
            raise RuntimeError("kappa < 0 with U_k != 0")
        ev.append((s, typ, eff, kap, dX, x))
    nnew = sum(1 for e in ev if e[2] == '+')
    if nnew != k:
        raise RuntimeError(f"level {k}: {nnew} new stages")
    return ev


def exact_blocks(ev):
    blocks = []
    cur = None
    prev_s = 0
    for (s, typ, eff, kap, dX, x) in ev:
        sep = typ in 'AB' or eff == 'd'
        if sep:
            if cur is not None and cur['new']:
                blocks.append(cur)
            cur = None
            prev_s = s
            continue
        if cur is None:
            cur = dict(a=s - 1, kappa=kap, new=[], X0=dX)
        if kap != cur['kappa']:
            raise RuntimeError("kappa changes inside an exact block")
        if eff == '+':
            cur['new'].append(s)
            cur['b'] = s
            cur['Xb'] = dX
    if cur is not None and cur['new']:
        blocks.append(cur)
    return blocks


def analyze_block(S, k, blk, nodes_key):
    """Q*, J, t of one exact block; returns a dict of the quantities and raises on any failed proof step."""
    F = S.F
    a, b, q = blk['a'], blk['b'], len(blk['new'])
    Uka, Ukb = S.Ubasis(k, a), S.Ubasis(k, b)
    U1a, U1b = S.Ubasis(k + 1, a), S.Ubasis(k + 1, b)
    if Uka.shape[0] - Ukb.shape[0] != q or U1a.shape[0] - U1b.shape[0] != q:
        raise RuntimeError("q differs from the drops of U")
    # complement of U_k(b) in U_k(a)
    R, piv = F.rref(np.concatenate([Ukb, Uka], axis=0))
    if len(piv) != Uka.shape[0]:
        raise RuntimeError("U_k(b) not inside U_k(a)")
    # choose complement rows greedily
    comp = []
    cur = Ukb
    for i in range(Uka.shape[0]):
        cand = np.concatenate([cur, Uka[i:i + 1]], axis=0)
        if la.rank(F, cand) > cur.shape[0]:
            cur = cand
            comp.append(i)
    Ub = Uka[comp]
    if Ub.shape[0] != q:
        raise RuntimeError("complement size")
    # U_k(a) cap U_(k+1)(b) = U_k(b), and U_k(a) + U_(k+1)(b) = U_(k+1)(a):  [Ub; U1b] is a basis of U1a
    M = np.concatenate([Ub, U1b], axis=0)
    if la.rank(F, M) != M.shape[0] or M.shape[0] != U1a.shape[0]:
        raise RuntimeError("inclusion U_k(a)/U_k(b) -> U_(k+1)(a)/U_(k+1)(b) not an isomorphism")
    if la.rank(F, np.concatenate([M, U1a], axis=0)) != M.shape[0]:
        raise RuntimeError("U_k(a) + U_(k+1)(b) != U_(k+1)(a)")
    # J and t map U_k(a) into U_(k+1)(a)
    JU, TU = S.J(Ub), S.T(Ub)
    Xj = la.solve_rows(F, M, JU)[:, :q]
    Xt = la.solve_rows(F, M, TU)[:, :q]
    # also J U_k(b), t U_k(b) inside U_(k+1)(b)
    if Ukb.shape[0]:
        la.solve_rows(F, U1b, S.J(Ukb))
        la.solve_rows(F, U1b, S.T(Ukb))
    JJ = F.matmul(Xj, Xj)
    if not F.iszero(JJ):
        raise RuntimeError("J^2 != 0 on Q*")
    if not F.iszero(F.red(F.matmul(Xj, Xt) - F.matmul(Xt, Xj))):
        raise RuntimeError("tJ != Jt on Q*")
    mult = Counter(nodes_key[s] for s in blk['new'])
    tot = 0
    rk_by_c = {}
    for cval, m in mult.items():
        Mc = F.red(Xt - F.mul_scalar_rows(F.eye(q), cval)) if not isinstance(F, la.Qf) else Xt - F.eye(q) * cval
        Kc = la.left_kernel(F, Mc)
        if Kc.shape[0] != m:
            raise RuntimeError(f"eigenspace of t at node {cval}: dim {Kc.shape[0]} != multiplicity {m}")
        tot += m
        rk = la.rank(F, F.matmul(Kc, Xj))
        if rk > m // 2:
            raise RuntimeError(f"rank of J on G_c = {rk} > floor({m}/2)")
        rk_by_c[cval] = rk
    if tot != q:
        raise RuntimeError("eigenvalue multiplicities do not add up to q")
    rkJ = la.rank(F, Xj)
    if rkJ != sum(rk_by_c.values()):
        raise RuntimeError("rank J != sum of ranks on the eigenspaces")
    # e_exact: coefficient of t on U_(k+1)(b)
    e_exact = 1 if F.iszero(U1b[:, 1]) else 0
    if blk['Xb'] == 0 and e_exact:
        raise RuntimeError("e = 1 although X(b) = 0")
    kerJ = q - rkJ
    if kerJ > blk['kappa'] + e_exact:
        raise RuntimeError(f"dim ker = {kerJ} > kappa + e = {blk['kappa'] + e_exact}")
    pairs = sum(m // 2 for m in mult.values())
    return dict(q=q, kappa=blk['kappa'], eX=1 if blk['Xb'] else 0, e=e_exact, pairs=pairs, rankJ=rkJ, kerJ=kerJ,
                mult=sorted(mult.values(), reverse=True))


def analyze(path, field=None, deep=True, verbose=False):
    t0 = time.time()
    d, F, K, A, c, eta, orders = load(path, field)
    # sanity: A strictly lower triangular
    n = len(eta)
    for i in range(n):
        for j in range(i, n):
            if A[i, j] != 0:
                raise RuntimeError("A not strictly lower triangular")
    S = System(F, K, A, c, eta)
    if S.h != orders:
        raise RuntimeError(f"orders differ: recomputed {S.h} stored {orders}")
    nodes_key = [int(v) % F.p if not isinstance(F, la.Qf) else Fraction(v) for v in c]
    out = []
    for k in range(2, K - 1):
        ev = level_events(S, k)
        bl = exact_blocks(ev)
        for blk in bl:
            q = len(blk['new'])
            if q > 2 * blk['kappa'] + (1 if blk['Xb'] else 0):
                raise RuntimeError("L1 violated")
            if deep:
                r = analyze_block(S, k, blk, nodes_key)
            else:
                mult = Counter(nodes_key[s] for s in blk['new'])
                r = dict(q=q, kappa=blk['kappa'], eX=1 if blk['Xb'] else 0, e=None,
                         pairs=sum(m // 2 for m in mult.values()), mult=sorted(mult.values(), reverse=True))
            r.update(k=k, a=blk['a'], b=blk['b'], stages=blk['new'])
            out.append(r)
        if verbose:
            s = " ".join(f"{t}{e}" for (_, t, e, _, _, _) in ev if e != '0')
            print(f"  k={k}: {s}")
    return dict(file=path.split('/')[-1], K=K, n=n, field=F.name(), blocks=out, secs=time.time() - t0,
                nodes=[str(v) for v in nodes_key], h=S.h)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--field', default='auto', help="auto | P (mod 2147483579 also for Q files) | p=<prime>")
    ap.add_argument('--shallow', action='store_true')
    ap.add_argument('--out', default=None)
    ap.add_argument('-v', action='store_true')
    a = ap.parse_args()
    res = []
    for f in a.files:
        fld = None
        if a.field == 'P':
            fld = la.Fp(P_DEFAULT)
        elif a.field.startswith('p='):
            fld = la.Fp(int(a.field[2:]))
        r = analyze(f, fld, deep=not a.shallow, verbose=a.v)
        nb = len(r['blocks'])
        nexc = sum(1 for b in r['blocks'] if b['q'] > b['kappa'] + (b['e'] if b['e'] is not None else b['eX']))
        print(f"{r['file']}: K={r['K']} n={r['n']} field={r['field']} exact blocks={nb} excess={nexc} "
              f"maxq={max([b['q'] for b in r['blocks']] or [0])} time={r['secs']:.1f}s", flush=True)
        res.append(r)
    if a.out:
        with open(a.out, 'x') as fh:
            json.dump(res, fh, default=str)


if __name__ == '__main__':
    main()
