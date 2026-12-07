"""Elimination over Z for the generic part of (I)x(I'): run with python-flint.  Uses F, kd, r0,r1,r2 from case_II_own.py."""
import time, sys
from case_II_own import *
import flint
from flint import fmpz_mpoly_ctx, Ordering, fmpz_poly
ctx=fmpz_mpoly_ctx.get(('a','c','d'),Ordering.lex)
def conv(f):
    f=clear(f); P=Poly(f,a,c,d); from math import gcd
    cs=[int(x) for x in P.coeffs()]; g=0
    for x in cs: g=gcd(g,x)
    return ctx.from_dict({tuple(m):int(x)//g for m,x in P.terms()})
A,C,D=ctx.gens()
Ff=conv(F); K=conv(kd)
W=expand(2*r0+d*r1+d**2*r2); N=expand(d*r0)
Fpoly=Poly(clear(refl(F)),e)                      # F(e,d) as a cubic in e
Fh=expand(sum(co*N**i*W**(Fpoly.degree()-i) for (i,),co in Fpoly.terms())); H=conv(Fh)
def show(nm,P):
    c0,fs=P.factor(); print(nm,'degrees',P.degrees(),'factors',[(f.degrees(),m,(str(f) if len(f.to_dict())<12 else '...')) for f,m in fs],flush=True); return fs
t0=time.time()
S1=Ff.resultant(K,'a'); fS=show('S1=Res_a(F,kd)',S1)
U1=Ff.resultant(H,'a'); fU=show('U1=Res_a(F,F^h)',U1); print('time',time.time()-t0,flush=True)
import pickle; pickle.dump(([(f.to_dict(),m) for f,m in fS],[(f.to_dict(),m) for f,m in fU]),open('elim_own.pkl','wb'))
