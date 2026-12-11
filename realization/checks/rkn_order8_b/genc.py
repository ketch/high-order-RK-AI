"""Check B of realization/rkn/order8/NOTES.md: own generator of the (8,7) systems.

Written for this check from the definitions in realization/rkn/NOTES.md (Sections 0, 2, 3.1) and the statements of
order8/NOTES.md Section 2; it does not use gen8.py or rkn_trees.py.

Order conditions of linear problems y'' = M(t) y (words w in the letters A (degree 2) and C (degree 1)):
    d . (w 1) = <Q_w>          for deg w <= p-1,
    b . (w 1) = <(1-t) Q_w>    for deg w <= p-2,
with Q_w = w(J^2, t) 1 (letter A -> J^2, double integration from 0; letter C -> multiplication by t), <f> = int_0^1 f.
Columns w 1 are built right to left (C: entrywise product with c; A: matrix product).

Structure vectors (n = number of stages):
    nu_j  = A c^j - c^(j+2)/((j+1)(j+2))          (column; v := nu_0)
    rho_j = d C^j A - d p_j(C), p_j = (J*)^2 t^j  (row; J* f = int_t^1 f; w := rho_0)
Flags (each adds the listed polynomials, all entries k = 1..n unless said otherwise):
    bhat0        b := d (1 - c)  (substituted)
    c<k>=<q>     node value (substituted);  R<i>_<j>: c_j = c_i (substituted, classes merged)
    START        v_k
    END          rho0_k
    FF           (c_k - c_1) v_k,  nu1_k - (c_1/3) v_k
    TF           (c_k - c_2) nu1_k,  nu2_k - (c_2/2) nu1_k
    ROWS         (c_k - c_n) rho0_k,  (1 - c_n)^2 rho1_k - 2 p_1(c_n) rho0_k
    ROWSE<i>     (c_k - c_i) rho1_k,  rho2_k - lam rho1_k          (lam new unknown)
    C4a          (A v)_k;                C4b  nu2_k - al v_k - be (A v)_k     (al, be new)
    R4a          (w A)_k;                R4b  rho2_k - ga w_k - de (w A)_k    (ga, de new)
    K1only       v_k for k = 2..n
    NU0z<list>   v_k for k in list;      RH0z<list>  rho0_k for k in list
    NZ<expr>     Rabinowitsch z * expr - 1, expr in {c<k>, 1-c<k>, d<k>, r0_<k> (= rho0_k), r1_<k> (= rho1_k)}
Usage: python3 genc.py p n PRIME OUT.ms FLAGS   (writes an msolve input; coefficients reduced mod PRIME, no parentheses)
"""
import sys
from fractions import Fraction as Fr
from math import lcm
from sympy.polys.rings import ring
from sympy.polys.domains import QQ


# ---------- polynomials in t with Fraction coefficients (lists, index = power) ----------
def tp_mul_t(q):
    return [Fr(0)] + list(q)


def tp_J2(q):
    return [Fr(0), Fr(0)] + [qk / ((k + 1) * (k + 2)) for k, qk in enumerate(q)]


def tp_antider(q):
    return [Fr(0)] + [qk / (k + 1) for k, qk in enumerate(q)]


def tp_at(q, x):
    return sum(qk * x ** k for k, qk in enumerate(q))


def tp_Jstar(q):
    """int_t^1 q = Q(1) - Q(t)."""
    Q = tp_antider(q)
    out = [-x for x in Q]
    out[0] += tp_at(Q, Fr(1))
    return out


def tp_mean(q):
    return sum(qk / (k + 1) for k, qk in enumerate(q))


def tp_one_minus_t_times(q):
    out = list(q) + [Fr(0)]
    for k, qk in enumerate(q):
        out[k + 1] -= qk
    return out


def p_j(j):
    return tp_Jstar(tp_Jstar([Fr(0)] * j + [Fr(1)]))


# ---------- the system ----------
class System:
    def __init__(self, p, n, flags):
        self.p, self.n = p, n
        self.flags = [f for f in flags.split(',') if f]
        n = self.n
        # node classes: union-find over 1..n, values from c<k>=<q>
        parent = list(range(n + 1))

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x
        vals = {}
        for f in self.flags:
            if f.startswith('R') and '_' in f and f[1:].replace('_', '').isdigit():
                i, j = map(int, f[1:].split('_'))
                ri, rj = find(i), find(j)
                parent[max(ri, rj)] = min(ri, rj)
        for f in self.flags:
            if f.startswith('c') and '=' in f:
                k, q = f[1:].split('=')
                vals.setdefault(int(k), Fr(q))
        cls_val = {}
        for k, q in vals.items():
            r = find(int(k))
            if r in cls_val and cls_val[r] != q:
                raise ValueError(f'conflicting node values in class of c{k}')
            cls_val[r] = q
        self.rep = {k: find(k) for k in range(1, n + 1)}
        # option valeq (used only to compare with the author's control inputs): node values of classes not
        # containing stage 1 or stage n are imposed as equations c_k - q instead of being substituted
        self.valeqs = {}
        if 'valeq' in self.flags:
            for r in list(cls_val):
                if r != find(1) and r != find(n):
                    self.valeqs[r] = cls_val.pop(r)
        self.cls_val = cls_val
        free_c = sorted({self.rep[k] for k in range(1, n + 1) if self.rep[k] not in cls_val})
        aux = []
        if 'C4b' in self.flags:
            aux += ['al', 'be']
        if 'R4b' in self.flags:
            aux += ['ga', 'de']
        if any(f.startswith('ROWSE') for f in self.flags):
            aux += ['lam']
        nz = [f for f in self.flags if f.startswith('NZ')]
        self.bhat0 = 'bhat0' in self.flags
        names = [f'a{i}_{j}' for i in range(2, n + 1) for j in range(1, i)]
        names += [f'c{k}' for k in free_c] + [f'd{k}' for k in range(1, n + 1)]
        if not self.bhat0:
            names += [f'b{k}' for k in range(1, n + 1)]
        names += aux + [f'z{m}' for m in range(1, len(nz) + 1)]
        self.names = names
        self.R, *gens = ring(','.join(names), QQ)
        G = dict(zip(names, gens))
        self.G = G
        R = self.R
        self.A = [[G[f'a{i}_{j}'] if j < i else R(0) for j in range(1, n + 1)] for i in range(1, n + 1)]
        self.c = [R(cls_val[self.rep[k]]) if self.rep[k] in cls_val else G[f'c{self.rep[k]}'] for k in range(1, n + 1)]
        self.d = [G[f'd{k}'] for k in range(1, n + 1)]
        self.b = [self.d[k] * (1 - self.c[k]) for k in range(n)] if self.bhat0 else [G[f'b{k}'] for k in range(1, n + 1)]

    # linear algebra helpers
    def Amul(self, x):
        n = self.n
        return [sum((self.A[i][j] * x[j] for j in range(i)), self.R(0)) for i in range(n)]

    def rowA(self, y):
        n = self.n
        return [sum((y[i] * self.A[i][j] for i in range(j + 1, n)), self.R(0)) for j in range(n)]

    def cpow(self, e):
        return [self.pw(ck, e) for ck in self.c]

    def pw(self, x, e):
        return self.R(1) if e == 0 else x ** e

    def nu(self, j):
        Acj = self.Amul(self.cpow(j))
        return [Acj[k] - self.c[k] ** (j + 2) / ((j + 1) * (j + 2)) for k in range(self.n)]

    def rho(self, j):
        pj = p_j(j)
        dCj = [self.d[k] * self.pw(self.c[k], j) for k in range(self.n)]
        dCjA = self.rowA(dCj)
        return [dCjA[k] - self.d[k] * sum((QQ(q.numerator, q.denominator) * self.pw(self.c[k], e)
                                           for e, q in enumerate(pj)), self.R(0)) for k in range(self.n)]

    def conditions(self):
        """Word conditions of order p (linear problems)."""
        p, n = self.p, self.n
        one = [self.R(1)] * n
        # by degree: list of (column, Q_w); a word L w' applies w' first, then L
        bydeg = {0: [(one, [Fr(1)])]}
        for k in range(1, p):
            lst = []
            if k >= 2:
                for col, q in bydeg[k - 2]:
                    lst.append((self.Amul(col), tp_J2(q)))
            for col, q in bydeg[k - 1]:
                lst.append(([self.c[i] * col[i] for i in range(n)], tp_mul_t(q)))
            bydeg[k] = lst
        eqs, nd, nb = [], 0, 0
        for k in range(p):
            for col, q in bydeg[k]:
                m = tp_mean(q)
                eqs.append(sum((self.d[i] * col[i] for i in range(n)), self.R(0)) - QQ(m.numerator, m.denominator))
                nd += 1
                if k <= p - 2:
                    m = tp_mean(tp_one_minus_t_times(q))
                    eqs.append(sum((self.b[i] * col[i] for i in range(n)), self.R(0)) - QQ(m.numerator, m.denominator))
                    nb += 1
        self.nd, self.nb = nd, nb
        return eqs

    def structure(self):
        n, c, G = self.n, self.c, self.G
        out = []
        need = set(self.flags)
        v = self.nu(0)
        nu1, nu2 = self.nu(1), self.nu(2)
        r0, r1, r2 = self.rho(0), self.rho(1), self.rho(2)
        p1 = p_j(1)
        p1cn = sum((QQ(q.numerator, q.denominator) * self.pw(c[n - 1], e) for e, q in enumerate(p1)), self.R(0))
        zi = 0
        for f in self.flags:
            if f == 'START':
                out += v
            elif f == 'END':
                out += r0
            elif f == 'FF':
                out += [(c[k] - c[0]) * v[k] for k in range(n)]
                out += [nu1[k] - c[0] / 3 * v[k] for k in range(n)]
            elif f == 'TF':
                out += [(c[k] - c[1]) * nu1[k] for k in range(n)]
                out += [nu2[k] - c[1] / 2 * nu1[k] for k in range(n)]
            elif f == 'ROWS':
                out += [(c[k] - c[n - 1]) * r0[k] for k in range(n)]
                out += [(1 - c[n - 1]) ** 2 * r1[k] - 2 * p1cn * r0[k] for k in range(n)]
            elif f.startswith('ROWSE'):
                i = int(f[5:]) - 1
                lam = G['lam']
                out += [(c[k] - c[i]) * r1[k] for k in range(n)]
                out += [r2[k] - lam * r1[k] for k in range(n)]
            elif f == 'C4a':
                out += self.Amul(v)
            elif f == 'C4b':
                Av = self.Amul(v)
                out += [nu2[k] - G['al'] * v[k] - G['be'] * Av[k] for k in range(n)]
            elif f == 'R4a':
                out += self.rowA(r0)
            elif f == 'R4b':
                wA = self.rowA(r0)
                out += [r2[k] - G['ga'] * r0[k] - G['de'] * wA[k] for k in range(n)]
            elif f == 'K1only':
                out += v[1:]
            elif f.startswith('NU0z'):
                out += [v[int(ch) - 1] for ch in f[4:]]
            elif f.startswith('RH0z'):
                out += [r0[int(ch) - 1] for ch in f[4:]]
            elif f.startswith('NZ'):
                zi += 1
                z = G[f'z{zi}']
                e = f[2:]
                if e.startswith('1-c'):
                    x = 1 - c[int(e[3:]) - 1]
                elif e.startswith('c'):
                    x = c[int(e[1:]) - 1]
                elif e.startswith('d'):
                    x = self.d[int(e[1:]) - 1]
                elif e.startswith('r0_'):
                    x = r0[int(e[3:]) - 1]
                elif e.startswith('r1_'):
                    x = r1[int(e[3:]) - 1]
                else:
                    raise ValueError(f)
                out.append(z * x - 1)
            elif f == 'valeq':
                for r, q in sorted(self.valeqs.items()):
                    out.append(G[f'c{r}'] - QQ(q.numerator, q.denominator))
            elif f in ('bhat0', 'lin') or (f.startswith('c') and '=' in f) or \
                    (f.startswith('R') and '_' in f and f[1:].replace('_', '').isdigit()):
                pass
            else:
                raise ValueError('unknown flag ' + f)
        return out

    def all_polys(self):
        """Nonzero polynomials (over QQ) of the system."""
        return [e for e in self.conditions() + self.structure() if e != 0]


def int_modp(e, prime):
    """Clear denominators, reduce mod prime: dict monom -> coefficient in [0, prime)."""
    den = 1
    for _, cf in e.terms():
        den = lcm(den, int(cf.denominator))
    out = {}
    for mon, cf in e.terms():
        x = int(cf.numerator) * (den // int(cf.denominator)) % prime
        if x:
            out[mon] = x
    return out


def write_ms(S, prime, path):
    polys = []
    used = set()
    for e in S.all_polys():
        dct = int_modp(e, prime)
        if not dct:
            continue
        terms = []
        for mon, cf in sorted(dct.items(), reverse=True):
            fac = [str(cf)]
            for v, k in zip(S.names, mon):
                if k:
                    used.add(v)
                    fac.append(v if k == 1 else f'{v}^{k}')
            terms.append('*'.join(fac))
        polys.append('+'.join(terms))
    names = [v for v in S.names if v in used]
    txt = ','.join(names) + '\n' + str(prime) + '\n' + ',\n'.join(polys) + '\n'
    assert '(' not in txt and ')' not in txt and '-' not in txt
    with open(path, 'x') as f:
        f.write(txt)
    return len(names), len(polys)


if __name__ == '__main__':
    p, n, prime, path, flags = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
    S = System(p, n, flags)
    nv, npol = write_ms(S, prime, path)
    print(f'{path}: {nv} variables, {npol} polynomials, flags {flags}')
