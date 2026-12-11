"""sweep_t1.py KIND SEED: own sweep of the constructions of h1_t1 (fam_t1.py) and of random x' = 1 spaces.
For each space: x, b, monomial, W cap Q = U, a block of 4 new stages + down stage with W(4) = U (exact, own search
cfg.find_block, independently verified), kappa, (R1), (R2), exact closure.  KIND: x2 | x1 | x1rand"""
import sys, json, random, time
from fractions import Fraction as Fr
import kx, cfg, fam_t1
kind, seed = sys.argv[1], int(sys.argv[2])
rng = random.Random(seed)
LAMS = [Fr(3), Fr(-1), Fr(2), Fr(5), Fr(1, 2), Fr(-3), Fr(0), Fr(1), Fr(7, 3), Fr(-2, 5), Fr(4)]

def run(par, W, U):
    t0 = time.time()
    rec = dict(kind=kind, par=par)
    try:
        S = kx.Space(W)
        xp, bpp = kx.gap_of(U)
        L = S.L
        WQ = kx.intersect(S.W, kx.span([kx.pad(q, L) for q in kx.Q1(U)], L), L)
        rec.update(x=S.x, b=S.b, mono=kx.has_monomial(W), xp=xp, bpp=bpp, WcapQ_is_U=(len(WQ) == xp),
                   degW=max(kx.deg(w) for w in S.W), degU=max(kx.deg(u) for u in U),
                   ordW=min(kx.ordp(w) for w in S.W), ordU=min(kx.ordp(u) for u in U))
        if S.b == 3 and not rec['mono'] and S.x == xp + 4:
            blk = cfg.find_block(S, U, 4, rng)
            rec['block'] = None if blk is None else dict(nodes=[str(c) for c in blk['nodes']], ok=all(blk[k] for k in ('ok_stage', 'ok_inj', 'ok_down', 'ok_U')))
            rec.update(cfg.r1_r2(S, U, rng, closure=True))
    except Exception as ex:
        rec['error'] = repr(ex)[:200]
    rec['sec'] = round(time.time() - t0, 2)
    print(json.dumps(rec, default=str), flush=True)

if kind in ('x2', 'x1'):
    for r in range(2, 8):
        for d in range(r + 3, 15):
            for lam in LAMS:
                W, U = (fam_t1.x2 if kind == 'x2' else fam_t1.x1)(r, d, lam, rng)
                run(dict(r=r, d=d, lam=str(lam)), W, U)
elif kind == 'x1rand':
    # random u (ord 2..3, degree 5..9, small random coefficients), W = <u, u', tu', s1, s2>,
    # s1 in {(tu')', u'', t u'', eigen-element at lam1}, s2 an eigen-element at lam2
    for i in range(int(sys.argv[3])):
        r = rng.choice([2, 3]); d = rng.randint(r + 3, 9); L = d + 4
        u = [Fr(0)] * L
        for m in range(r, d + 1): u[m] = Fr(rng.randint(-6, 6))
        u[r] = Fr(1); u[d] = u[d] or Fr(1)
        du = kx.Dp(u); tdu = kx.tmul(du)[:L]
        l1, l2 = rng.sample(LAMS, 2)
        ch = rng.choice(['tdu_prime', 'u2', 'tu2', 'eig'])
        def eig(lam):
            q = fam_t1.eigen_q([u], lam, rng, L)
            return fam_t1.divide_linear(q, lam) if lam != 0 else q[1:] + [Fr(0)]
        s1 = {'tdu_prime': lambda: kx.Dp(tdu), 'u2': lambda: kx.Dp(du), 'tu2': lambda: kx.tmul(kx.Dp(du))[:L], 'eig': lambda: eig(l1)}[ch]()
        run(dict(i=i, u=[str(a) for a in u[:d + 1]], s1=ch, lam1=str(l1), lam2=str(l2)), [u, du, tdu, s1, eig(l2)], [u])
