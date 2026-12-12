"""Construct a 29-stage tableau using a rational choice of three opening nodes."""
from fractions import Fraction
from pathlib import Path
import sys
from mpmath import mp
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'realization/one_more/order15'))
import core,tab29,mpref,nl29
mp.dps=145
core.set_one(mp.mpf(1))
tab29.TOL[0]=mp.mpf('1e-45')
example=root/'realization/one_more/order15/methods/s29_p15_first.txt'  # s29_p15_first.txt removed 2026-12-12; see realization/cleanup/METHODS.md
z=[mp.mpf(x) for x in example.read_text().splitlines()[1].split(' = ')[1].split()]
F=core.left_fun(z[:8]); y=z[1]
opening=[mp.mpf(7)/20,mp.mpf(7)/10,mp.mpf(9)/20]
def condition(q):
    return tab29.left_half(F,opening+[q]).zn2
for i in [38,39,37]+list(range(1,55)):
    a=mp.mpf(i)/50
    try:
        q=mp.findroot(condition,(a,a+mp.mpf('0.009')),tol=mp.mpf('1e-112'))
        if abs(condition(q))<mp.mpf('1e-100') and 0<q<1:break
    except (ZeroDivisionError,ValueError): pass
else: raise ArithmeticError('No regular opening node')
opening.append(q)
_,L,R,T=tab29.build(z,opening,z[14:19],z[19]);A,b,c=tab29.scaled(T)
assert max(abs(sum(row)-ci) for row,ci in zip(A,c)) < mp.mpf('1e-80')
assert max(q for _,_,q in L.bad+R.bad)<mp.mpf('1e-80')
p=root/'cgpt/s29-p15-rational-opening.txt'
if p.exists(): raise FileExistsError(p)
mpref.write(p,A,b,['29 stages, full order 15 numerical construction',
 'unknowns = '+' '.join(mp.nstr(x,110) for x in z),
 'opening = '+' '.join(mp.nstr(x,110) for x in opening)],105)
print('node c6/x',mp.nstr(q,35),'consistency',mp.nstr(max(core.CONS),4))
