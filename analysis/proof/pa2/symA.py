import sympy as s, sys, time, pickle
t,x,y,nu=s.symbols("t x y nu")
fam=int(sys.argv[1]); tl_i=int(sys.argv[2])
def M(k): return s.factorial(k)/s.prod([nu+i for i in range(1,k+2)])
def L(f):
    f=s.expand(f)
    return s.together(sum(a*M(k) for (k,),a in s.Poly(f,t).terms())) if f!=0 else 0
def J(f): return s.integrate(f,(t,0,t))
mm=s.Matrix(4,4,lambda i,j: M(1+i+j))
mo,h=[([1,x,x**2,x**3],t*(t-x)*(2*t-x)),([0,0,0,1],t*(t-x)),([1,0,0,0],t**2*(t-x))][fam]
aa=s.symbols('a0:4')
eqm=[s.expand(s.cancel((sum(aa[i]*M(i+k+1) for i in range(4))-mo[k])*s.prod([nu+i for i in range(1,k+6)]))) for k in range(4)]
co=[s.factor(e) for e in list(s.linsolve(eqm,aa))[0]]
p=sum(a*t**i for i,a in enumerate(co))
q=s.div(s.expand(p-p.subs(t,y)),t-y,t)[0]
common=[p.subs(t,y),L(q*J(J(h)))]
g=s.expand((t-y)*h); I=[L(t**j*g) for j in range(4)]; H=[L((1-t)**j*g) for j in range(4)]
tails=[[I[0]*I[2]-I[1]**2,I[1]*I[3]-I[2]**2,I[0]*I[3]-I[1]*I[2]],[H[1],H[2]],[H[2],H[3]],[H[3],y-1]]
eqs=[s.factor(s.numer(s.cancel(s.together(e)))) for e in common+tails[tl_i]]
# strip factors that depend only on nu (nonzero for nu>=0 checked below)
clean=[]
for e in eqs:
    c0,fl=s.factor_list(e); keep=1; dropped=[]
    for f,mu in fl:
        if f.free_symbols<= {nu}: dropped.append(f)
        else: keep*=f**mu
    clean.append(s.expand(keep)); print('dropped nu-only factors',dropped,flush=True)
t0=time.time()
G=s.groebner(clean,y,x,nu,order='lex',domain=s.QQ)
R=[e for e in G.exprs if e.free_symbols<= {nu}]
print('fam',fam,'tail',tl_i,'time %.1f'%(time.time()-t0),'elim:',[s.factor(e) for e in R],flush=True)
pickle.dump((clean,G.exprs),open('symA_%d_%d.pkl'%(fam,tl_i),'wb'))
