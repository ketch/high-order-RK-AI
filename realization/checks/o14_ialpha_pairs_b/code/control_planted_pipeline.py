# Checker B: planted openings through the pipeline's own moment map and test code (ring version) at p = 1000037:
# moments of each state -> g = M^{-1} m -> B(Jg, t^j) -> opening_report.  Also random vectors.
import sys, random
sys.path.insert(0, "code")
from ring import PF
from pipeline import Ctx
import opening_controls as oc
p = 1000037
oc.p = p
R = PF(p); ctx = Ctx(R)
rnd = random.Random(7)
gens = {"Ia": lambda: oc.Ia(rnd.randrange(1, p)), "Ib": lambda: oc.Ib(rnd.randrange(1, p)),
        "IIa": lambda: oc.IIa(rnd.randrange(1, p)), "IIb": lambda: oc.IIb(rnd.randrange(1, p), rnd.randrange(1, p)),
        "random": lambda: [rnd.randrange(p) for _ in range(5)]}
bad = 0
for st, gen in gens.items():
    for trial in range(10):
        v = gen()
        cc, mu = rnd.randrange(1, p), rnd.randrange(1, p)
        m = [rnd.randrange(p)] + [mu * pow(cc, j + 2, p) * v[j] % p for j in range(5)]
        g = [R.zero] + [sum((ctx.Minv[i][j] * m[j] for j in range(6)), R.zero) for i in range(6)]
        mb = ctx.moments(g)
        assert all((a - b).iszero() for a, b in zip(mb, m))
        rep = ctx.opening_report(mb)
        acc = {s2: rep[s2][1] == rep[s2][2] for s2 in ("Ia", "Ib", "IIa")}
        rej = {s2: rep[s2][0] > 0 for s2 in ("Ia", "Ib", "IIa")}
        for s2 in ("Ia", "Ib", "IIa"):
            if (s2 == st and not acc[s2]) or (s2 != st and not rej[s2]):
                bad += 1; print("UNEXPECTED", st, s2, rep)
        hz = all(x == "0" for x in rep["Ia_hankel"])
        if (st == "Ia") != hz:
            bad += 1; print("UNEXPECTED Hankel Ia", st, rep["Ia_hankel"])
        if (st == "IIa") != (rep["IIa_hankel"] == "0"):
            bad += 1; print("UNEXPECTED Hankel IIa", st, rep["IIa_hankel"])
    print(f"{st}: 10 planted vectors through g = M^-1 m and back; last report {rep}")
print("[M] planted controls through the pipeline: unexpected outcomes =", bad)
assert bad == 0
