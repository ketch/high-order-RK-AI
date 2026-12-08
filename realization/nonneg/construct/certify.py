"""Computer-assisted proof that an exact nonnegative method lies next to a numerical one (NOTES, Section 5).

Input: a numerical solution x of the reduced system (S), (T) of reduced.py. Entries below `zero` are set to 0.
A set V of as many entries as there are equations is chosen (pivoted QR); the other entries are rounded to
rationals and kept. Newton's method in rational arithmetic gives a rational point x0 with a tiny residual.
With G = (equations as functions of the entries in V), B a rational approximate inverse of G'(x0):
  eta = |B G(x0)|, q = |I - B G'(x0)|, K >= |B| |G''| on the box |x - x0| <= rho (max norm);
  if eta + (q + K rho) rho <= rho and q + K rho < 1, then G has exactly one zero in the box (Banach), and all coefficients are
  positive there if rho < min of the entries of x0 in V. All of this is evaluated in exact integer arithmetic.
  Bound for G'': every equation is f - g with f, g polynomials with nonnegative coefficients, so the sum over j,k of
  |d_j d_k (f-g)| on the box is at most 2(f+g)(x0 + rho + 1) by Taylor's formula (all Taylor coefficients are >= 0).
The zero x* solves (S), (T) exactly, so the method has order p. Order p+1 fails if one order condition of
order p+1 has at x0 a residual larger than its possible change in the box.
usage: python3 certify.py in.jsonl line out.txt [digits of the free parameters]
"""
import sys, json
from fractions import Fraction as Fr
import numpy as np, scipy.linalg
from reduced import Reduced
from trees import trees, size, gamma
DIG = 80; N = 10 ** DIG
def evaluate(s, xi, T, st, var=None, scale=N):
    """Integers: gamma*b*Phi_t*scale^|t| - scale^|t| for t in T, gamma*(A Phi_tau)_i*scale^|tau| - (c_i*scale)^|tau| for st, and derivatives
    with respect to the entries var, scaled by scale^(degree-1). Also the sums f+g."""
    m = s * (s - 1) // 2; nv = 0 if var is None else len(var)
    A = np.zeros((s, s), dtype=object); pos = []; q = 0
    for i in range(s):
        for j in range(i): A[i, j] = xi[q]; pos.append((i, j)); q += 1
    b = np.array(xi[m:], dtype=object); c = A.sum(axis=1)
    U, dU, Ph, dPh = {}, {}, {(): np.array([1] * s, dtype=object)}, {(): np.zeros((s, nv), dtype=object)}
    va = [(k, pos[v]) for k, v in enumerate(var or []) if v < m]; vb = [(k, v - m) for k, v in enumerate(var or []) if v >= m]
    def u(t):
        if t not in U:
            f, df = phi(t); U[t] = A.dot(f); d = A.dot(df) if nv else df
            for k, (i, j) in va: d[i, k] += f[j]
            dU[t] = d
        return U[t], dU[t]
    def phi(t):
        if t not in Ph:
            f, df = phi(t[1:]); g, dg = u(t[0]); Ph[t] = f * g; dPh[t] = df * g[:, None] + f[:, None] * dg
        return Ph[t], dPh[t]
    G, J, P = [], [], []
    for t in T:
        f, df = phi(t); g = gamma(t); v = g * int(b.dot(f)); n = scale ** size(t); G.append(v - n); P.append(v + n)
        if nv:
            d = b.dot(df)
            for k, i in vb: d[k] += f[i]
            J.append([g * int(z) for z in d])
    for i, t in st:
        f, df = u(t); g = gamma(t); n = size(t); ci = int(c[i-1]); G.append(g * int(f[i-1]) - ci ** n); P.append(g * int(f[i-1]) + ci ** n)
        if nv:
            d = [g * int(z) for z in df[i-1]]
            for k, (r, j) in va:
                if r == i - 1: d[k] -= n * ci ** (n - 1)
            J.append(d)
    return G, J, P
def certify(d, out=None, fdig=4, zero=1e-7, verbose=True):
    s, p, L = d['s'], d['p'], tuple(d['L']); R = Reduced(s, p, L, {int(k): v for k, v in d.get('q', {}).items()}); x = np.array(d['x']); x[x < zero] = 0
    nz = [int(q) for q in R.free if x[q] > 0]; ne = R.nr; deg = [size(t) for t in R.T] + [size(t) for i, t in R.st]
    def newton(x, V, it):
        for _ in range(it):
            r, J = R(x); x = x.copy(); x[V] -= np.linalg.lstsq(J[:, V], r, rcond=None)[0]
        return x
    J = R(x)[1].copy(); w = x[nz]; _, RR, piv = scipy.linalg.qr(J[:, nz] * np.minimum(w, .05), pivoting=True, mode='economic')
    rk = int((abs(np.diag(RR)) > 1e-9 * abs(RR[0, 0])).sum())
    if rk < ne: return f"rank {rk} < {ne} equations"
    V = sorted(nz[k] for k in piv[:ne]); F = [q for q in nz if q not in V]
    for dig in range(fdig, 12):
        y = x.copy(); y[F] = [float(round(v, dig)) if round(v, dig) > 0 else v for v in x[F]]
        try: y = newton(y, V, 12)
        except np.linalg.LinAlgError: continue
        if np.abs(R(y)[0]).max() < 1e-11 and y[V].min() > 0: break
    else: return "rounding failed"
    xi = [0] * R.n
    for q in F: xi[q] = int(Fr(repr(float(round(y[q], dig) if round(x[q], dig) > 0 else x[q]))) * N)
    for q in V: xi[q] = int(Fr(float(y[q])) * N)
    Binv = np.linalg.inv(R(y)[1][:, V]); Bf = [[Fr(float(v)) for v in row] for row in Binv]
    # Newton with the fixed double-precision inverse (linear convergence, about 10 digits per step)
    BD = 10 ** 25; Bi = np.array([[int(v * BD) for v in row] for row in Bf], dtype=object)
    for it in range(40):
        G = evaluate(s, xi, R.T, R.st)[0]; g = np.array([v // N ** (n - 1) for v, n in zip(G, deg)], dtype=object)
        dx = Bi.dot(g)
        for k, q in enumerate(V): xi[q] -= int(dx[k]) // BD
        if max(abs(int(v)) for v in g) < 10 ** 6: break
    # exact test
    G, J, _ = evaluate(s, xi, R.T, R.st, V)
    g = [Fr(v, N ** n) for v, n in zip(G, deg)]; Jx = [[Fr(v, N ** (n - 1)) for v in row] for row, n in zip(J, deg)]
    B = [[Fr(int(v), BD) for v in row] for row in Bi]
    eta = max(abs(sum(a * h for a, h in zip(row, g))) for row in B)
    CS = 10 ** 60   # common denominators keep the matrix product cheap; rounding is bounded by 'slack'
    Ji = np.array([[int(v * CS) for v in row] for row in Jx], dtype=object); M = Bi.dot(Ji)
    nB = max(sum(abs(v) for v in row) for row in B); slack = nB * ne * Fr(1, CS) * 1
    q0 = max(sum(abs(Fr(int(v), BD * CS) - (i == k)) for k, v in enumerate(row)) for i, row in enumerate(M)) + ne * slack
    rho = Fr(1, 10 ** 40)
    one = [v + (N + N // 10 ** 40) if q in set(V) else v for q, v in enumerate(xi)]
    P = evaluate(s, one, R.T, R.st)[2]; K = nB * max(2 * Fr(v, N ** n) for v, n in zip(P, deg))
    ok = eta + (q0 + K * rho) * rho <= rho and q0 + K * rho < 1 and rho < min(Fr(xi[q], N) for q in V) and all(xi[q] >= 0 for q in range(R.n))
    # order p+1 fails
    T1 = trees(p + 1); G1, _, _ = evaluate(s, xi, T1, []); P1 = evaluate(s, one, T1, [])[2]
    bad = [(abs(Fr(v, N ** (p+1))) - rho * Fr(w, N ** (p+1)), t) for v, w, t in zip(G1, P1, T1)]
    nbad = sum(v > 0 for v, t in bad); fails = nbad > 0
    info = dict(s=s, p=p, L=L, equations=ne, free_parameters=len(F), digits=dig, eta=float(eta), q=float(q0), K=float(K), rho=1e-40,
                proved=bool(ok), order_p_plus_1_fails=fails, failing=nbad, of=len(T1), min_positive=float(min(Fr(v, N) for v in xi if v > 0)), max=float(max(Fr(v, N) for v in xi)))
    if verbose: print(info)
    if out and ok and fails:
        m = R.m; q = 0
        def dec(v):
            t = str(v).rjust(DIG + 1, '0'); t = t[:-DIG] + '.' + t[-DIG:]; return t.rstrip('0').rstrip('.')
        with open(out, 'w') as f:
            f.write(f"# {s}-stage explicit Runge-Kutta method of order {p}, all coefficients nonnegative\n# layers of stages 2..{s}: {L}\n")
            name = {(i-1)*(i-2)//2 + j - 1: f"a{i},{j}" for i in range(2, s + 1) for j in range(1, i)}; name.update({m + i - 1: f"b{i}" for i in range(1, s + 1)})
            f.write(f"# certified (certify.py): there is an exact method of order {p} with the same zeros, with exactly the listed values at the {len(F)} entries\n# {' '.join(name[q_] for q_ in F)}\n")
            f.write(f"# and with its other {ne} entries within 1e-40 of the listed values; order {p+1} fails\n")
            f.write("# lines: 'a i j value', 'b i value'; entries not listed are exactly zero\n")
            for i in range(1, s + 1):
                for j in range(1, i):
                    if xi[q] > 0: f.write(f"a {i} {j} {dec(xi[q])}\n")
                    q += 1
            for i in range(1, s + 1):
                if xi[m + i - 1] > 0: f.write(f"b {i} {dec(xi[m+i-1])}\n")
    return info
if __name__ == "__main__":
    D = [json.loads(l) for l in open(sys.argv[1])]; d = D[int(sys.argv[2])]
    r = certify(d, sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 4)
    if isinstance(r, str): print(r)
