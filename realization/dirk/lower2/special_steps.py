"""special_steps.py: where the explicit proof of (L2) (growth9/NOTES.md, Lemma 2) stops working if a_ii != 0.  Exact (sympy).  NOTES.md, Section 5.
v: column with polynomial v(t), w = Jv, u = J^2v, relation Q v + l w + c u = 0, Q = t(t-X), l = l1(t-X), l1 = -(e-1) (e = order of u at 0, e >= 3).
s3: first stage with A^2v != 0; h its node, a its diagonal entry; v = v_s3, p = (Av)_s3, be = (A^2v)_s3 = 1; V0, VX: sums of a_(s3,j) v_j over j < s3 with node 0, X."""
from sympy import *
X,a,h,v,p,V0,VX,c,e,t=symbols('X a h v p V0 VX c e t'); be=1; l1=-(e-1); Q=t*(t-X); l=l1*(t-X); c2=c-l1+2
Qh,lh,dQ=Q.subs(t,h),l.subs(t,h),diff(Q,t).subs(t,h)
eq=[Qh*v+lh*p+c*be, Qh*p+(lh-dQ+c2*a)*be, a*be-h*be+X*be, X*VX+a*h*v-(h*p-be), X**2*VX+a*h**2*v-(h*(h*p-be)-(X-a)*be), p-(V0+VX+a*v)]
eq=[expand(q.subs(h,X+a)) for q in eq]
comb=expand(eq[4]-X*eq[3])            # a^2 h v - a h p + X, h = X+a
print('second combination:',factor(comb)); test=expand(comb - (a*eq[0]-eq[1])); print('minus (a*relation - A*relation):',factor(test))
print('explicit stage, a = 0: equation 2 becomes',factor(eq[1].subs(a,0)),' -> contradiction, X != 0')
vv=(-X/(a**2*(X+a))).subs(a,X/c); VXv=simplify(((-1-a*(X+a)*v)/X).subs(a,X/c).subs(v,vv)); V0v=simplify((-VXv-(a*v).subs(a,X/c).subs(v,vv)))
res=[simplify(q.subs({p:0,v:vv,VX:VXv,V0:V0v}).subs(a,X/c)) for q in eq]; print('implicit stage, a = X/c, p = 0: all six equations:',res)
assert test.has(e) and all(x==0 for x in res)
