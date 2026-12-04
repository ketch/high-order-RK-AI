import sympy as s, sys, time
t,x,y=s.symbols("t x y")
n=int(sys.argv[1])
def M(k): return s.Rational(s.factorial(k)*s.factorial(n),s.factorial(n+k+1))   # ∫(1-t)^n t^k
def L(f):
    f=s.expand(f)
    return sum(a*M(k) for (k,),a in s.Poly(f,t).terms()) if f!=0 else 0
def J(f): return s.integrate(f,(t,0,t))
mm=s.Matrix(4,4,lambda i,j: M(1+i+j))
fams=[([1,x,x**2,x**3],t*(t-x)*(2*t-x)),([0,0,0,1],t*(t-x)),([1,0,0,0],t**2*(t-x))]
ok=True
for mo,h in fams:
    co=mm.inv()*s.Matrix(mo); p=sum(a*t**i for i,a in enumerate(co))
    q=s.div(p-p.subs(t,y),t-y,t)[0]
    common=[s.numer(s.together(e)) for e in (p.subs(t,y),L(q*J(J(h))))]
    g=s.expand((t-y)*h); I=[L(t**j*g) for j in range(4)]; H=[L((1-t)**j*g) for j in range(4)]
    tails=[[I[0]*I[2]-I[1]**2,I[1]*I[3]-I[2]**2,I[0]*I[3]-I[1]*I[2]],[H[1],H[2]],[H[2],H[3]],[H[3],y-1]]
    for k,tl in enumerate(tails):
        G=s.groebner(common+[s.numer(s.together(e)) for e in tl],y,x,domain=s.QQ,order='grevlex')
        r=list(G.exprs)==[1]; ok&=r
        if not r: print('n',n,'family',mo,'tail',k,'NOT {1}:',G.exprs)
print('n',n,'all twelve {1}:',ok)
