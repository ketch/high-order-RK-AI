# Checker B: consistency of the algebra computation with the degree-one place, and a non-unit detection control.
import sys
sys.path.insert(0, "code")
from ring import AF
from pipeline import Ctx
from place import load_F, load_curve, load_U, curve_coeffT, polyval_mod
E = "../../../cgpt/order14-24/bb/round5"
p, D0 = int(sys.argv[1]), int(sys.argv[2])
Fc = load_F(E + "/ia-eliminant.txt")
R = AF(p, Fc); ctx = Ctx(R); Dg = R.gen()
C = load_curve("../o14_round5_b/data/curve_QQ.txt"); U = load_U(E + "/ia-inverse.txt.gz", {16, 17})
C17, C18 = R.from_poly(curve_coeffT(C, 17)), R.from_poly(curve_coeffT(C, 18))
T = (C18 * R.from_poly(U[16]) - C17 * R.from_poly(U[17])) / (C18 * R.from_poly(U[17]))
res = ctx.full(Dg, T)
ev = lambda a: polyval_mod([int(x) for x in a.v], D0, p)
print(f"p = {p}, D0 = {D0}: T -> {ev(T)}, c -> {ev(res['src']['c'])}, t -> {ev(res['t'])}, w -> {ev(res['w'])}, Y -> {ev(res['Y'])}")
for nm in ("w", "Y"):
    m = res["assign"][nm]["m"]
    hk = ctx.hankel_Ia(m)
    print(f"  {nm}: I-alpha Hankel minors at D0: {[ev(x) for x in hk]}; II-alpha Hankel det at D0: {ev(ctx.hankel_IIa(m))}")
x = Dg - D0
print("non-unit control: D - D0 has gcd degree with F:", x.gcddeg(), "(expect 1)")
