"""Positive controls for cut_ideals.py. (1) the equations without (I),(II) vanish at the relaxed solution of Section 8, (I),(II) do not;
(2) write a Singular file for G1 x X1 without (I),(II) (must be NOTUNIT).   usage: python3 control.py DIR CHAR"""
import sys; sys.path.insert(0,'../../cat10_theory')
from cut_ideals import *
from sympy import lambdify
import relaxed_module as rm, mpmath as mp
c0,a0=mp.mpf('0.868610764154697'),mp.mpf('0.525299819984192'); Ph,Ps=rm.spaces(c0,a0); Y=-rm.I(rm.pmul(rm.refl(Ph),rm.J(Ps)))/rm.I(rm.pmul(rm.refl(Ph),rm.J(Ph)))
cv,av,yv=mp.findroot(rm.eqs,(c0,a0,Y),tol=1e-90,maxsteps=50)
ev=lambda L:[mp.nstr(abs(lambdify((c,a,d,e,x0,x1,y0,y1),f,'mpmath')(cv,av,cv,av,yv,1,yv,1)),3) for f in L]
xs,ys,eo,eg,eb=system(1,1,'-','-'); print('base',ev(eo+eg+eb)); 
for k in ('I','II'): q=system(1,1,k,k); print(k,ev(q[2][2:]),ev(q[3][2:]))
out,ch=sys.argv[1],sys.argv[2]; os.makedirs(out,exist_ok=True)
eqs=[clear(f.subs({x1:1,y1:1})) for f in eo+eg+eb]+[expand(z*c*d-1)]
open(f'{out}/control.sing','w').write(f'ring r={ch},(a,c,d,e,x0,y0,z),dp;\nideal I='+',\n'.join(str(f).replace('**','^') for f in eqs)+';\nideal H=std(I);\nif (reduce(poly(1),H)==0) { print("control UNIT"); } else { print("control NOTUNIT dim "+string(dim(H))+" mult "+string(mult(H))); }\nquit;\n')
# symmetric branch d=c, e=a, x0=y0: solutions must exist
sy=[clear(f.subs({x1:1,y1:1}).subs({d:c,e:a,x0:y0},simultaneous=True)) for f in eo+eg+eb]; sy=[f for f in sy if f!=0]+[expand(z*c-1)]
os.makedirs(out+'s',exist_ok=True)
open(f'{out}s/control_sym.sing','w').write(f'ring r={ch},(z,y0,a,c),dp;\nideal I='+',\n'.join(str(f).replace('**','^') for f in sy)+';\nideal H=std(I);\nif (reduce(poly(1),H)==0) { print("control_sym UNIT"); } else { print("control_sym NOTUNIT dim "+string(dim(H))+" mult "+string(mult(H))); ideal T=eliminate(H,z*y0*a); print(T); factorize(T[1]); }\nquit;\n')
