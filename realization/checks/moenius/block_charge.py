"""least c(N,w,a)/(w sqrt N) over w, a (preprint: 2.82497, 2.82914, 2.82939, 2.82871, 2.82854 at N = 10^3..10^7); also the bound of Lemma 'local block'"""
import math
from sharp import c_count
for N in (10**3, 10**4, 10**5):
    s = math.sqrt(N); W = range(max(1, int(.7*s)), int(2.4*s)); A = range(max(1, int(.4*s)), int(1.2*s)); st = 1 if N < 10**5 else 1
    if N == 10**5: W, A = range(int(1.25*s), int(1.6*s)), range(int(.6*s), int(.85*s))
    v, w, a = min((c_count(N, w, a)/w/s, w, a) for w in W for a in A); print(N, round(v, 5), "at w, a =", w, a, "(range searched: w", W, ", a", A, ")")
for N in range(1, 400):
    a = math.isqrt(N//2); a += 2*a*a < N
    for w in range(1, math.isqrt(2*N)+1): assert 2*a*a >= N and c_count(N, w, a) <= N+w*math.sqrt(2*N)+w*w/2+3*w+1e-9
for D in range(0, 150):
    for R in range(2, 60):
        N = D+R+1; w0 = math.isqrt(2*N); a = math.isqrt(N//2); a += 2*a*a < N; r = R-1
        assert (r//w0)*c_count(N, w0, a)+(c_count(N, r % w0, a) if r % w0 else 0) <= (2*math.sqrt(2*N)+10)*R+9*N
print("bounds of Lemmas 'local block' (N < 400) and 'driven solver' (D < 150, R < 60): ok")
