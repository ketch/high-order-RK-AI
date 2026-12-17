"""Exact selection of the real points of the tower Q(t, w, s, r) of build_exact.py, with sign evaluations of
polynomials with rational coefficients at rational points only (no interval or ball arithmetic):
- isolating intervals (lo, hi) of the real roots of h12 by Sturm sequences and exact bisection;
- the sign of an element g(t) of K12 at the root in (lo, hi) by Sylvester's theorem (Tarski query): for the signed
  remainder sequence of (h12, h12' g), V(lo) - V(hi) = #{roots with g > 0} - #{roots with g < 0}; with exactly one
  root in (lo, hi) this is +1 or -1 (0 would mean g = 0 there, excluded by gcd(h12, g) = 1);
- delta = q1^2 - 4 q0 q2 (w = sqrt(delta) real iff delta > 0), disc = N1^2 - 4 N0 N2 (s real iff disc > 0), and
  disc_r = z0 + z1 s (z0, z1 in K12): its sign for s = +-sqrt(disc) from the signs of z0, z1 and z0^2 - z1^2 disc.
python3 realsign.py      (uses half_exact.pkl and line_1o10_39o50.pkl)"""
import pickle, flint
from fractions import Fraction as Fr
src = open('numeric_method.py').read(); i = src.index('def parse'); j = src.index('roots = [mp.re')
exec(src[i:j])
E = pickle.load(open('half_exact.pkl', 'rb')); Lp = pickle.load(open('line_1o10_39o50.pkl', 'rb'))
q = lambda cs: flint.fmpq_poly([flint.fmpq(Fr(c).numerator, Fr(c).denominator) for c in cs])
h = q(E['h12'])
def sgn(x): return (x > 0)-(x < 0)
def sturm_seq(p0, p1):
    seq = [p0, p1]
    while seq[-1].degree() > 0 or (seq[-1].degree() == 0 and not seq[-1].is_zero()):
        r = seq[-2] % seq[-1]
        if r.is_zero(): break
        seq.append(-r)
    return seq
def V(seq, x):
    s = [sgn(p(x)) for p in seq]; s = [v for v in s if v != 0]
    return sum(1 for a, b in zip(s, s[1:]) if a != b)
assert h.gcd(h.derivative()).degree() == 0, 'h12 not squarefree'
S0 = sturm_seq(h, h.derivative())
B = flint.fmpq(10**6)                                    # Cauchy bound is far smaller; checked below
assert V(S0, -B)-V(S0, B) == 4, 'expected 4 real roots'
ivs = [(-B, B)]; done = []
while ivs:
    lo, hi = ivs.pop(); n = V(S0, lo)-V(S0, hi)
    if n == 0: continue
    if n == 1 and hi-lo < flint.fmpq(1, 10**6): done.append((lo, hi)); continue
    mid = (lo+hi)/2
    if h(mid) == 0: raise SystemExit('root at a dyadic point')
    ivs += [(lo, mid), (mid, hi)]
done.sort()
def red(g): return g % h
def tarski(g, lo, hi):
    g = red(g); assert h.gcd(g).degree() == 0, 'g vanishes at a root of h12'
    S = sturm_seq(h, red(h.derivative()*g) if False else h.derivative()*g)
    return V(S, lo)-V(S, hi)
q9 = [q(c) for c in E['q9']]; delta = red(q9[1]*q9[1]-4*q9[2]*q9[0])
N = [q(parse(x[0])) for x in Lp['N']]; be = q(parse(Lp['be'][0]))
disc = red(N[1]*N[1]-4*N[2]*N[0])
# disc_r = z0 + z1 s, from sigma2 = (-N1 + s)/(2 N2), sigma1 = 1/2 + be sigma2 (in K12 = Q[t]/(h12); inverses by xgcd)
def inv(g):
    G, u, v = g.xgcd(h); assert G.degree() == 0; return red(u*(1/G.coeffs()[0]))
i2n2 = inv(2*N[2]); A0 = red(-N[1]*i2n2); A1 = i2n2
S10 = red(flint.fmpq_poly([flint.fmpq(1, 2)])+be*A0); S11 = red(be*A1)
z0 = red(S10*S10+S11*S11*disc-4*A0); z1 = red(2*S10*S11-4*A1)
z2 = red(z0*z0-z1*z1*disc)
for lo, hi in done:
    sd, sc = tarski(delta, lo, hi), tarski(disc, lo, hi)
    line = 'root of h12 in (%s, %s) ~ %.8f: sign delta %+d, sign disc %+d' % (lo, hi, float(lo), sd, sc)
    if sd > 0 and sc > 0:
        s0, s1, s2 = tarski(z0, lo, hi), tarski(z1, lo, hi), tarski(z2, lo, hi)
        for ss in (1, -1):        # s = ss sqrt(disc)
            a, b = s0, s1*ss
            sr = a if a == b else (a if s2 > 0 else -a)   # sign of z0 + z1 s: same signs, or the larger square wins
            line += ' | s = %+d sqrt(disc): sign disc_r %+d' % (ss, sr)
    print(line)
