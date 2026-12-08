"""Components of the family of s-stage DIRK methods of linear order p: random starts (Levenberg-Marquardt), then for every solution the zero diagonal entries,
the dimension of the family and its rank on the nodes.  usage: python3 components.py s p seed seconds [first stage explicit: 1/0]"""
import numpy as np, sys, time, json
from collections import Counter
class Sys:
    def __init__(self, s, p, expl=1):
        self.s, self.p = s, p; self.ent = [(i, j) for i in range(s) for j in range(i+1) if not (expl and i == j == 0)]; self.I = np.array([e[0] for e in self.ent]); self.J = np.array([e[1] for e in self.ent]); self.m = len(self.ent); self.N = self.m+s
        # pairing form: rows b u, |u| <= q1, columns w 1, |w| <= q2, q1+q2 = p-1
        self.q2 = p//2; self.q1 = p-1-self.q2
    def rj(self, x, jac=True):
        s, m = self.s, self.m; A = np.zeros((s, s)); A[self.I, self.J] = x[:m]; b = x[m:]; c = A.sum(1); I, J = self.I, self.J; ar = np.arange(m)
        X = np.ones((1, s)); dX = np.zeros((1, s, m)); R = []; G = []; dc = np.zeros((s, m)); dc[I, ar] = 1
        for j in range(self.p):
            R.append((j+1)*(X@b)-1); g = np.zeros((len(X), self.N)); g[:, :m] = np.tensordot(dX, b, (1, 0)) if 0 else np.einsum('lbm,b->lm', dX, b); g[:, m:] = X; G.append((j+1)*g)
            if j < self.p-1:
                dA = np.matmul(A, dX); dA[:, I, ar] += X[:, J]; dC = dX*c[None, :, None]+X[:, :, None]*dc[None]; XA, XC = (j+1)*X@A.T, X*c; dX = dC if j == 0 else np.concatenate([(j+1)*dA, dC]); X = XC if j == 0 else np.concatenate([XA, XC])
        return np.concatenate(R), np.concatenate(G)
def solve(S, x, it=250, bound=60):
    r, J = S.rj(x); F = r@r; lam = 1e-2; hist = []
    for t in range(it):
        H = J.T@J; g = J.T@r; D = np.diag(H)+1e-8; ok = False
        for _ in range(10):
            try: dx = -np.linalg.solve(H+lam*np.diag(D), g)
            except np.linalg.LinAlgError: lam *= 5; continue
            y = x+dx; rn, Jn = S.rj(y); Fn = rn@rn
            if np.isfinite(Fn) and Fn < F: ok = True; break
            lam *= 4
        if not ok: break
        x, r, J, F = y, rn, Jn, Fn; lam = max(lam/6, 1e-13); hist.append(F)
        if F < 1e-25 or np.abs(x).max() > bound: break
        if t > 40 and hist[-1] > .97*hist[-15] and F > 1e-14: break
    return x, F**.5
def analyze(S, x):
    r, J = S.rj(x); n = np.linalg.norm(J, axis=1); U, sv, Vt = np.linalg.svd(J/np.maximum(n, 1e-30)[:, None], full_matrices=True); k = int((sv > 1e-8*sv[0]).sum()); N = Vt[k:]; C = np.zeros((S.s, S.N))
    for q, i in enumerate(S.I): C[i, q] = 1
    sc = np.linalg.svd(C@N.T)[1] if len(N) else np.zeros(1); return len(N), int((sc > 1e-6).sum()), sv[k-1]/sv[0], sv[k]/sv[0] if k < len(sv) else 0
if __name__ == '__main__':
    s, p, sd, lim = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); ex = int(sys.argv[5]) if len(sys.argv) > 5 else 1; S = Sys(s, p, ex); rng = np.random.default_rng(sd); T = time.time(); tr = 0; cnt = Counter(); seen = {}
    while time.time()-T < lim:
        tr += 1; c = np.sort(rng.uniform(0, 1, s)) if rng.random() < .5 else rng.uniform(0, 1.2, s); c[0] = 0 if ex else c[0]; A = np.zeros((s, s))
        for i in range(s):
            w = rng.normal(size=i+1)*.5+1/(i+1); A[i, :i+1] = w/w.sum()*c[i] if abs(w.sum()) > .2 else c[i]/(i+1)
        b = rng.dirichlet(np.ones(s)); x = np.concatenate([A[S.I, S.J], b]); x, F = solve(S, x)
        if F < 1e-10:
            A = np.zeros((s, s)); A[S.I, S.J] = x[:S.m]; z = tuple(i+1 for i in range(s) if abs(A[i, i]) < 1e-7); bz = tuple(i+1 for i in range(s) if abs(x[S.m+i]) < 1e-7); d, rk, g1, g2 = analyze(S, x); key = (z, bz, d, rk); cnt[key] += 1
            if key not in seen: seen[key] = 1; print(tr, round(time.time()-T), 'explicit', z, 'b=0', bz, 'dim', d, 'rank on nodes', rk, 'gap %.0e %.0e' % (g1, g2), 'max %.1f' % abs(x).max(), 'c', np.round(A.sum(1), 4), flush=True); open('tmp/comp_%d_%d_%d.txt' % (s, p, sd), 'a').write(json.dumps(dict(key=str(key), x=list(x)))+'\n')
    print('tries', tr, 'solutions', sum(cnt.values()), dict(cnt))
