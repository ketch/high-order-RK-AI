"""First block of an end system: s-stage method of linear order P on [0,1] (then the endpoint stage with row b), plus
`extra` further rows rho_i on the s+1 stages, of order o_i with a free functional F_i that is independent of the known
functionals E0, E1, int t^j (j <= P-1-o) of that order.   Levenberg-Marquardt over A, b, rho, F with exact Jacobian.
usage: python3 block.py s P o1,o2,.. seed seconds outfile [nodes=K or free]"""
import numpy as np, sys, time, json, itertools
from core import lm, lobatto_inner
def known(P, o):
    K = [np.array([1.]+[0]*o), np.ones(o+1)]+[1/np.arange(q+1, q+o+2) for q in range(P-o)]
    return np.array(K)
class Block:
    def __init__(self, s, P, orders, nodes=None):
        self.s, self.P, self.o, self.nodes = s, P, list(orders), nodes
        self.ent = [(i, j) for i in range(1, s) for j in range(i+1)]
        self.I = np.array([e[0] for e in self.ent]); self.J = np.array([e[1] for e in self.ent]); self.m = len(self.ent); self.na = self.m+s
        self.KF, self.Uo = [], []
        for o in self.o:
            K = known(P, o); Q, _ = np.linalg.qr(K.T); self.KF.append(K)
        self.off = []; N = self.na
        for o in self.o: self.off.append(N); N += s+1+o+1
        self.N = N
    def unpack(self, x):
        s = self.s; A = np.zeros((s+1, s+1)); A[self.I, self.J] = x[:self.m]; A[s, :s] = x[self.m:self.na]; return A
    def resjac(self, x, jac=True):
        s, n, na = self.s, self.s+1, self.na; A = self.unpack(x); c = A.sum(1); ar = np.arange(na)
        I = np.concatenate([self.I, [s]*s]); J = np.concatenate([self.J, np.arange(s)])
        dc = np.zeros((n, na)); dc[I, ar] = 1
        R, Js = [], []; X = np.ones((1, n)); dX = np.zeros((1, n, na)); top = self.P-1
        b = A[s]
        for j in range(top+1):
            R.append((j+1)*(X@b)-1)
            if jac:
                G = np.zeros((len(X), self.N)); G[:, :na] = np.einsum('b,lbm->lm', b, dX); G[:, self.m:na] += X[:, :s]; Js.append((j+1)*G)
            for i, o in enumerate(self.o):
                if j <= o:
                    k = self.off[i]; rho, Fv = x[k:k+n], x[k+n:k+n+o+1]; R.append(X@rho-Fv[j])
                    if jac:
                        G = np.zeros((len(X), self.N)); G[:, :na] = np.einsum('b,lbm->lm', rho, dX); G[:, k:k+n] = X; G[:, k+n+j] = -1; Js.append(G)
            if j < top:
                if jac:
                    dC = dX*c[None, :, None]+X[:, :, None]*dc[None]
                    if j: dA = np.einsum('ab,lbm->lam', A, dX, optimize=True); dA[:, I, ar] += X[:, J]; dA *= j+1; dX = np.concatenate([dA, dC])
                    else: dX = dC
                X = np.concatenate([(j+1)*X@A.T, X*c]) if j else X*c
        # gauge: F_i orthogonal to the known functionals and to the earlier F of the same order, norm 1
        for i, o in enumerate(self.o):
            k = self.off[i]+n; Fv = x[k:k+o+1]
            for K in self.KF[i]:
                R.append([K@Fv])
                if jac: G = np.zeros((1, self.N)); G[0, k:k+o+1] = K; Js.append(G)
            R.append([Fv@Fv-1])
            if jac: G = np.zeros((1, self.N)); G[0, k:k+o+1] = 2*Fv; Js.append(G)
        if self.nodes is not None:
            R.append(c[1:s]-self.nodes[1:s])
            if jac: G = np.zeros((s-1, self.N)); G[:, :na] = dc[1:s]; Js.append(G)
        R = np.concatenate(R); return (R, np.concatenate(Js)) if jac else R
    def analyze(self, x):
        r, J = self.resjac(x); sc = np.linalg.norm(J, axis=0)+1e-300; U, S, Vt = np.linalg.svd(J/sc, full_matrices=True)
        S = np.concatenate([S, np.zeros(max(0, self.N-len(S)))])
        g = S[:-1]/np.maximum(S[1:], 1e-17); i = int(np.argmax(np.where(S[:-1] > 1e-9, g, 0))); K = (Vt[i+1:]/sc).T; K = np.linalg.qr(K)[0] if K.shape[1] else K
        dc = np.zeros((self.s, self.N)); dc[self.I, np.arange(self.m)] = 1; sv = np.linalg.svd(dc@K, compute_uv=False) if K.shape[1] else np.zeros(1)
        return dict(dim=self.N-i-1, gap=[float(S[i]), float(S[i+1])], noderank=int((sv > 1e-7).sum()), sv=[float('%.1e' % v) for v in sv])
if __name__ == '__main__':
    s, P = int(sys.argv[1]), int(sys.argv[2]); orders = [int(v) for v in sys.argv[3].split(',') if v]; sd = int(sys.argv[4]); lim = float(sys.argv[5]); out = sys.argv[6]
    K = int(sys.argv[7]) if len(sys.argv) > 7 and sys.argv[7] != 'free' else None
    rng = np.random.default_rng(sd); T = time.time(); tr = ok = 0
    while time.time()-T < lim:
        tr += 1; nodes = None
        if K:
            Y = lobatto_inner(K); d = rng.choice([*Y[K//2:], 1.]); V = np.array([y/d for y in Y if abs(y-d) > 1e-12]+([1/d] if d < 1 else []))
            while True:
                nodes = np.array([0, *rng.choice(V, s-2), 1.])
                if len(set(nodes[1:s])) >= s-3 and all(nodes[i] != nodes[i+1] for i in range(s-1)): break
        B = Block(s, P, orders, nodes); x = np.concatenate([rng.normal(size=B.m)*.4, rng.random(s)/s, rng.normal(size=B.N-B.na)*.4])
        if K:
            A = B.unpack(x); A[1:s, 0] += nodes[1:s]-A[1:s].sum(1); x[:B.m] = A[B.I, B.J]
        hist = []
        def stop(t, F, rel, x): hist.append(F); return np.abs(x).max() > 300 or (t > 60 and F > .5*hist[-30])
        x, F = lm(B.resjac, x, it=400, stop=stop)
        if F < 1e-9:
            ok += 1; a = B.analyze(x); A = B.unpack(x); rec = dict(F=F, **a, c=[round(v, 4) for v in A.sum(1)], max=float(abs(x[:B.na]).max()), x=list(x), try_=tr)
            open(out, 'a').write(json.dumps(rec)+'\n')
            print(tr, round(time.time()-T), '%.0e' % F, a['dim'], a['noderank'], a['gap'], rec['c'], 'max %.1f' % rec['max'], flush=True)
    print('done tries', tr, 'ok', ok, flush=True)
