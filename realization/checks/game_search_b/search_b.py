"""Checker B: own short search on the one-end problem modulo P = 2147483579 (independent code).

Row model (Lemma A of realization/growth_measure/NOTES.md): a stage has node c_s, order h_s, functional nu_s on
P_(h_s) (moments nu(t^i)) and row r_s (entry 1 at s, entries only at stages <= s).  M_j = span{nu_s|P_j : h_s >= j},
u_j = j+1 - dim M_j; admissible at k iff u_k = 0.
New stage (node y, order H, functional nu): needs rows alpha, sigma, combinations of the rows with h_s >= H-1,
with functionals nu o J and nu o (t-y) on P_(H-1), sigma vanishing at the stages with node y.  Then
r_i = sigma_i / (c_i - y) (c_i != y), r_i = 0 (c_i = y), r_new = 1; A_new = alpha - sum_i r_i A_i,
eta_new = nu(1) - sum_i r_i eta_i.

Moves: chain(y, m, H), m = 1, 2, 3: m stages with node y, orders H..H+m-1, functionals psi o J^(m-i), psi on
P_(H+m-1).  Conditions (derived here): psi o J^m in M_(H-1) and psi o J^(m-i) o (t-y) in M^(y)_(H+i-2), i = 1..m
(old rows; the chain stage i-1 is the integration predecessor of stage i, and chain rows cannot enter sigma since
they do not vanish at their own stage).  Every stage is then added by the single-stage rule above (which re-solves
alpha, sigma), and must be useful (nu_i not in M_(h_i) before it).  The last stage of a chain is built at the
highest order H' for which a functional nu' with nu'|P_h = nu mod M_h exists.
Nodes: 2 fresh random ones, every earlier node, and "special" fresh nodes: roots in F_P of det(L E(y) R), where
E(y) is the (affine in y) matrix of the chain conditions, kept if the rank of E(y) really drops.
Beam over the number of stages; score = sum_j u_j (smaller is better), duplicates (same u and same sorted
orders) removed.

The result is written in the format of realization/game_search/res/*.json and must be checked by verify_b.py.
"""
import json, random, sys, time
import flint

P = 2147483579
rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)


def inv(a):
    return pow(a % P, P - 2, P)


INV = [0] + [inv(i) for i in range(1, 200)]


def mat(rows, ncols):
    return flint.nmod_mat(rows, P) if rows else flint.nmod_mat(0, ncols, P)


def rank(rows, ncols):
    if not rows:
        return 0
    return mat(rows, ncols).rank()


def solve_affine(E, rhs, ncols):
    """E: list of rows (len ncols), rhs list or None (homogeneous).  Returns (particular, nullbasis) or None."""
    if rhs is None:
        rhs = [0] * len(E)
    if not E:
        return [0] * ncols, [[1 if i == j else 0 for i in range(ncols)] for j in range(ncols)]
    aug = mat([E[i] + [rhs[i]] for i in range(len(E))], ncols + 1)
    R, r = aug.rref()
    R = [[int(R[i, j]) for j in range(ncols + 1)] for i in range(r)]
    piv = []
    for row in R:
        p = next(j for j in range(ncols + 1) if row[j])
        if p == ncols:
            return None
        piv.append(p)
    part = [0] * ncols
    for row, p in zip(R, piv):
        part[p] = row[ncols]
    free = [j for j in range(ncols) if j not in set(piv)]
    basis = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for row, p in zip(R, piv):
            v[p] = (-row[f]) % P
        basis.append(v)
    return part, basis


def randcomb(part, basis):
    v = list(part)
    for b in basis:
        a = rng.randrange(P)
        for i in range(len(v)):
            if b[i]:
                v[i] = (v[i] + a * b[i]) % P
    return v


# functional operators on moment vectors
def fJ(psi, l, d):
    """(psi o J^l)(t^i), i = 0..d, as a linear form in psi: returns list of (index, coeff) per i."""
    out = []
    for i in range(d + 1):
        c = 1
        for q in range(i + 1, i + l + 1):
            c = c * INV[q] % P
        out.append((i + l, c))
    return out


class State:
    def __init__(self, k):
        self.k = k
        self.c = [0]
        self.h = [k]
        self.nu = [[1] + [0] * k]          # ev_0
        self.rows = [[1]]
        self.A = [[0]]
        self.eta = [1]
        self.log = [('start',)]

    def copy(self):
        s = State.__new__(State)
        s.k = self.k
        s.c = list(self.c); s.h = list(self.h); s.nu = [list(v) for v in self.nu]
        s.rows = [list(r) for r in self.rows]; s.A = [list(r) for r in self.A]; s.eta = list(self.eta)
        s.log = list(self.log)
        return s

    @property
    def n(self):
        return len(self.c)

    def S(self, j):
        return [s for s in range(self.n) if self.h[s] >= j]

    def dimM(self, j):
        return rank([self.nu[s][:j + 1] for s in self.S(j)], j + 1)

    def u(self):
        return [j + 1 - self.dimM(j) for j in range(self.k + 1)]

    def useful(self, nu, H):
        rows = [self.nu[s][:H + 1] for s in self.S(H)]
        return rank(rows + [nu[:H + 1]], H + 1) > rank(rows, H + 1)

    # ---------------- single stage by Lemma A
    def stage_eqs(self, y, H, ncols_extra=0):
        """Equations for (nu on P_H, beta1 over S, beta2 over S): nu o J = beta1 N, nu o (t-y) = beta2 N,
        (beta2 R) vanishes at the y-stages.  Returns (E, S, layout)."""
        S = self.S(H - 1)
        ns = len(S)
        nv = H + 1
        ncols = nv + 2 * ns + ncols_extra
        E = []
        for i in range(H):
            row = [0] * ncols
            row[i + 1] = INV[i + 1]
            for a, s in enumerate(S):
                row[nv + a] = (-self.nu[s][i]) % P
            E.append(row)
        for i in range(H):
            row = [0] * ncols
            row[i + 1] = (row[i + 1] + 1) % P
            row[i] = (row[i] - y) % P
            for a, s in enumerate(S):
                row[nv + ns + a] = (-self.nu[s][i]) % P
            E.append(row)
        for col in [i for i in range(self.n) if self.c[i] == y]:
            row = [0] * ncols
            for a, s in enumerate(S):
                row[nv + ns + a] = self.rows[s][col] if col < len(self.rows[s]) else 0
            E.append(row)
        return E, S, nv, ncols

    def add_stage(self, y, H, nu, beta=None):
        """Add a stage with the given functional (length >= H+1); beta = (beta1, beta2) if known."""
        E, S, nv, ncols = self.stage_eqs(y, H)
        ns = len(S)
        if beta is None:
            # fix nu: append equations nu_i = given
            Efix = [r for r in E]
            rhs = [0] * len(E)
            for i in range(nv):
                row = [0] * ncols; row[i] = 1
                Efix.append(row); rhs.append(nu[i] % P)
            sol = solve_affine(Efix, rhs, ncols)
            if sol is None:
                return False
            v = randcomb(*sol)
            b1 = v[nv:nv + ns]; b2 = v[nv + ns:]
        else:
            b1, b2 = beta
        n = self.n
        alpha = [0] * n
        sigma = [0] * n
        for a, s in enumerate(S):
            if b1[a]:
                for i, x in enumerate(self.rows[s]):
                    alpha[i] = (alpha[i] + b1[a] * x) % P
            if b2[a]:
                for i, x in enumerate(self.rows[s]):
                    sigma[i] = (sigma[i] + b2[a] * x) % P
        r = [0] * n
        for i in range(n):
            if self.c[i] == y:
                assert sigma[i] == 0
            else:
                r[i] = sigma[i] * inv(self.c[i] - y) % P
        Anew = list(alpha)
        for i in range(n):
            if r[i]:
                for j in range(n):
                    if self.A[i][j]:
                        Anew[j] = (Anew[j] - r[i] * self.A[i][j]) % P
        etanew = (nu[0] - sum(r[i] * self.eta[i] for i in range(n))) % P
        for row in self.A:
            row.append(0)
        self.A.append(Anew + [0])
        self.eta.append(etanew)
        self.rows.append(r + [1])
        self.c.append(y)
        self.h.append(H)
        self.nu.append([x % P for x in nu[:H + 1]] + [0] * (self.k - H))
        return True

    def extend_and_add(self, y, H, nu):
        """Add the stage at the highest order H' >= H with nu' = nu mod M_H on P_H."""
        best = None
        T = self.S(H)
        for H2 in range(self.k, H, -1):
            E, S, nv, ncols0 = self.stage_eqs(y, H2, ncols_extra=len(T))
            ncols = ncols0
            ns = len(S)
            off = nv + 2 * ns
            rhs = [0] * len(E)
            Eall = list(E)
            for i in range(H + 1):
                row = [0] * ncols
                row[i] = 1
                for a, s in enumerate(T):
                    row[off + a] = (-self.nu[s][i]) % P
                Eall.append(row); rhs.append(nu[i] % P)
            sol = solve_affine(Eall, rhs, ncols)
            if sol is not None:
                v = randcomb(*sol)
                best = (H2, v[:nv] + [0] * (self.k - H2), (v[nv:nv + ns], v[nv + ns:nv + 2 * ns]))
                break
        if best is None:
            return self.add_stage(y, H, nu), H
        H2, nu2, beta = best
        return self.add_stage(y, H2, nu2, beta), H2

    # ---------------- chains
    def chain_eqs(self, y, m, H, ycols=True):
        """Unknowns: psi (D+1, D = H+m-1), beta_0 over S_(H-1), beta_i over S_(H+i-2) (i = 1..m).
        Returns E0, E1 (E = E0 + y E1), ncols, D."""
        D = H + m - 1
        blocks = [self.S(H - 1)] + [self.S(H + i - 2) for i in range(1, m + 1)]
        offs = [D + 1]
        for b in blocks[:-1]:
            offs.append(offs[-1] + len(b))
        ncols = offs[-1] + len(blocks[-1])
        E0, E1 = [], []
        # psi o J^m on P_(H-1) = beta_0 N
        for i, (idx, cf) in enumerate(fJ(None, m, H - 1)):
            row = [0] * ncols
            row[idx] = cf
            for a, s in enumerate(blocks[0]):
                row[offs[0] + a] = (-self.nu[s][i]) % P
            E0.append(row); E1.append([0] * ncols)
        # psi o J^(m-i) o (t - y) on P_(H+i-2) = beta_i N
        for i in range(1, m + 1):
            d = H + i - 2
            l = m - i
            forms = fJ(None, l, d + 1)
            for q in range(d + 1):
                row0 = [0] * ncols; row1 = [0] * ncols
                idx, cf = forms[q + 1]
                row0[idx] = (row0[idx] + cf) % P
                idx, cf = forms[q]
                row1[idx] = (row1[idx] - cf) % P
                for a, s in enumerate(blocks[i]):
                    row0[offs[i] + a] = (-self.nu[s][q]) % P
                E0.append(row0); E1.append(row1)
            if ycols:
                for col in [t for t in range(self.n) if self.c[t] == y]:
                    row = [0] * ncols
                    for a, s in enumerate(blocks[i]):
                        row[offs[i] + a] = self.rows[s][col] if col < len(self.rows[s]) else 0
                    E0.append(row); E1.append([0] * ncols)
        return E0, E1, ncols, D

    def try_chain(self, y, m, H):
        E0, E1, ncols, D = self.chain_eqs(y, m, H)
        E = [[(a + y * b) % P for a, b in zip(r0, r1)] for r0, r1 in zip(E0, E1)]
        sol = solve_affine(E, None, ncols)
        if sol is None or not sol[1]:
            return None
        child = self.copy()
        v = randcomb(*sol)
        psi = v[:D + 1]
        for i in range(1, m + 1):
            Hi = H + i - 1
            l = m - i
            nu = [0] * (self.k + 1)
            for q, (idx, cf) in enumerate(fJ(None, l, Hi)):
                nu[q] = psi[idx] * cf % P
            if not child.useful(nu, Hi):
                return None
            if i < m:
                ok = child.add_stage(y, Hi, nu)
            else:
                ok, Hf = child.extend_and_add(y, Hi, nu)
            if not ok:
                return None
        child.log.append(('chain', y, m, H))
        return child

    def special_nodes(self, m, H, maxroots=4):
        E0, E1, ncols, D = self.chain_eqs(0, m, H, ycols=False)
        if not E0:
            return []
        M0 = mat(E0, ncols); M1 = mat(E1, ncols)
        y0 = rng.randrange(1, P)
        r = (M0 + M1 * y0).rank()
        if r == 0:
            return []
        L = mat([[rng.randrange(P) for _ in range(len(E0))] for _ in range(r)], len(E0))
        R = mat([[rng.randrange(P) for _ in range(r)] for _ in range(ncols)], r)
        A0 = L * M0 * R; A1 = L * M1 * R
        deg = min(r, sum(1 for row in E1 if any(row)))
        xs = [rng.randrange(1, P) for _ in range(deg + 1)]
        vals = [int((A0 + A1 * x).det()) for x in xs]
        # Lagrange interpolation
        X = flint.nmod_poly([0, 1], P)
        f = flint.nmod_poly([0], P)
        for i, xi in enumerate(xs):
            term = flint.nmod_poly([vals[i]], P)
            den = 1
            for j, xj in enumerate(xs):
                if j != i:
                    term = term * (X - xj)
                    den = den * (xi - xj) % P
            f = f + term * inv(den)
        if f.is_zero():
            return []
        out = []
        nodes = set(self.c)
        for (root, mult) in f.roots():
            yv = int(root)
            if yv == 0 or yv in nodes:
                continue
            if (M0 + M1 * yv).rank() < r:
                out.append(yv)
            if len(out) >= maxroots:
                break
        return out


def children(st, k, use_special=True):
    u = st.u()
    out = []
    nodes = sorted(set(st.c))
    for m in (1, 2, 3):
        for H in range(1, k - m + 2):
            if any(u[H + i - 1] == 0 for i in range(1, m + 1)):
                continue
            ys = [('fresh', rng.randrange(1, P)) for _ in range(2)] + [('rep', y) for y in nodes]
            if use_special:
                try:
                    ys += [('spec', y) for y in st.special_nodes(m, H)]
                except Exception as ex:
                    print('special failed', ex, file=sys.stderr)
            for tag, y in ys:
                ch = st.try_chain(y, m, H)
                if ch is not None:
                    ch.log[-1] = ch.log[-1] + (tag,)
                    out.append(ch)
    return out


def beam(k, B, use_special=True, tlimit=3600):
    t0 = time.time()
    frontier = {1: [State(k)]}
    seen_counts = 1
    while True:
        cnt = min(frontier)
        states = frontier.pop(cnt)
        # dedupe and select
        uniq = {}
        for s in states:
            uu = s.u()
            key = (tuple(uu), tuple(sorted(s.h)))
            sc = sum(uu)
            if key not in uniq:
                uniq[key] = (sc, s)
        sel = sorted(uniq.values(), key=lambda x: x[0])[:B]
        best_u = sel[0][0]
        print('stages %d: %d states, best sum u = %d, %.0fs' % (cnt, len(uniq), best_u, time.time() - t0), flush=True)
        for sc, s in sel:
            if s.u()[k] == 0:
                return s
        for sc, s in sel:
            for ch in children(s, k, use_special):
                frontier.setdefault(ch.n, []).append(ch)
        if time.time() - t0 > tlimit:
            return None


def dump(s, k, path):
    u = s.u()
    d = {'k': k, 'stages': s.n, 'orders': s.h, 'nodes': s.c, 'A': s.A, 'eta': s.eta, 'P': P,
         'log': s.log, 'NU': s.nu}
    json.dump(d, open(path, 'w'))


if __name__ == '__main__':
    k = int(sys.argv[1]); B = int(sys.argv[2])
    out = sys.argv[4] if len(sys.argv) > 4 else None
    s = beam(k, B)
    if s is None:
        print('no system found within the time limit')
    else:
        print('RESULT k = %d: %d stages, orders %s' % (k, s.n, s.h))
        print('moves:', s.log)
        if out:
            dump(s, k, out)
