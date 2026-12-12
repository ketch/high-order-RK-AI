"""Run with python3 -B check.py exact or python3 -B check.py ORDER."""
from pathlib import Path
import sys
import runpy
import sympy as sp

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "realization/checks/order16_end"))
import dims

t = sp.Symbol("t")
K = sp.expand(t * sp.jacobi(8, 1, 1, 2*t-1) / 9)
coeff = [int(K.coeff(t, i)) for i in range(10)]
methods = {
    12: "search/solutions/s19_p12_realization_smallcoef.txt",
    13: "search/solutions/s22_p13_realization_first.txt",
    14: "search/solutions/s25_p14_realization_first.txt",
    15: "search/solutions/s28_p15_realization_first.txt",
    16: "search/solutions/s31_p16_realization_first.txt",
    17: "search/solutions/s35_p17_realization_first.txt",
    18: "search/solutions/s39_p18_realization_first.txt",
    19: "search/solutions/s43_p19_realization_first.txt",
    20: "search/solutions/s47_p20_cgpt.txt",
    21: "search/solutions/s52_p21_cgpt.txt",
    22: "search/solutions/s56_p22_cgpt.txt",
    23: "search/solutions/s60_p23_cgpt.txt",
    24: "search/solutions/s65_p24_cgpt.txt",
    25: "search/solutions/s71_p25_cgpt.txt",
    26: "search/solutions/s76_p26_cgpt.txt",
    27: "search/solutions/s83_p27_cgpt.txt",
    28: "realization/moderate/explicit8/methods/erk28_89_a.txt",  # erk28_89_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    29: "search/solutions/s94_p29_certify29_c29s.txt",
    30: "realization/moderate/explicit12/methods/erk30_101_a.txt",  # erk30_101_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    31: "realization/moderate/explicit7/methods/erk31_109_a.txt",  # erk31_109_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
}


def exact():
    assert coeff == [0,1,-44,616,-4004,14014,-28028,32032,-19448,4862]
    JK = sp.integrate(K, (t,0,t))
    assert sp.gcd(K,JK) == t and K.subs(t,1) == 1
    assert all(sp.integrate(K*(1-t)*t**j,(t,0,1)) == 0 for j in range(8))
    print("K coefficients, eight weighted moments, gcd verified. Integral:", JK.subs(t,1))
    runpy.run_path(str(root / "cgpt/order16-proof-check/check.py"))["exact"]()


def control(order):
    mp = dims.mp
    A,b,n = dims.load(root / methods[order])
    c = [mp.fsum(row) for row in A]
    assert max(abs(mp.fdot(b,col)-w*(1-x)) for col,w,x in zip(zip(*A),b,c)) < mp.mpf("1e-35")
    for side in ("L","R"):
        eta = [mp.mpf(1)]*n
        if side == "R":
            A = [list(reversed(row)) for row in reversed(list(zip(*A)))]
            c = [1-x for x in reversed(c)]
            eta = list(reversed(b))
        def av(v):
            return [mp.fdot((a,x) for a,x in zip(row[:i],v) if a) for i,row in enumerate(A)]
        def cv(v):
            return [x*w for x,w in zip(c,v)]
        basis, fresh, F, mon = [], [], {}, [eta]
        for k in range(1,10):
            mon.append(cv(mon[-1]))
            if k>=2:
                gens = [[v-w/k for v,w in zip(av(mon[-2]),mon[-1])]]
                for v in fresh:
                    gens.extend((av(v),cv(v)))
                fresh = []
                for v in gens:
                    if dims.add(basis,v):
                        fresh.append(basis[-1][1])
            F[k] = [v for _,v in basis]
        def pivots(k):
            # Row restriction, one stage at a time, absolute tolerance on the
            # entries of the globally scaled basis.
            B = []
            return [i for i,row in enumerate(zip(*F[k]),1) if dims.add(B,list(row))]
        def tail(k,m):
            cols = F[k]+mon[:k+1]
            return dims.rank(cols)-dims.rank([v[:m] for v in cols])
        ps = [pivots(k) for k in (7,8,9)]
        ds = [len(F[k]) for k in range(5,10)]
        kc = [w*mp.polyval(list(reversed(coeff)),x) for w,x in zip(eta,c)]
        def inc(m):
            cols = [v[1:m] for v in F[9]]
            return dims.rank(cols+[kc[1:m]])-dims.rank(cols)
        tails = (tail(7,15),tail(6,13))
        # Test the order-nine prefix obstruction for every represented
        # nonzero node through 13. In the pivot argument y is stage 13.
        kernel = dims.null(zip(*(v[:12] for v in F[8]+mon[1:9])),len(F[8])+8)
        for y in c[:13]:
            if abs(y)<dims.TOL:
                continue
            target = [y**j/(j+1) for j in range(1,9)]
            scale = max(abs(z) for z in target)
            assert any(abs(mp.fdot(row[-8:],target))>dims.TOL*scale for row in kernel)
        if ds[:3]==[5,7,9] and len(F[4])==4:
            assert ps[0][-1]==10
        if ds[:4] == [5,7,9,11]:
            assert ps[0][-1]<=11 and ps[1][-1]<=14
        print(order,n,side,ds,[p[-1] for p in ps],tails,inc(15),inc(n-1))
        if 20<=order<=23 and side=="R":
            assert ds == [5,7,9,11,14] and tails==(2,1) and ps[-1][-1]==16


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1]=="exact":
        exact()
    else:
        control(int(sys.argv[1]))
