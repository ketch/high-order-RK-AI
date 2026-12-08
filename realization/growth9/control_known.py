"""control_known.py: the openings of ../moderate/explicit20to22/NOTES.md, Section 3 modulo small primes: root of the quintic, v0, then g = (t-p)(t-w) from
t g Phi''' - 2 g Phi'' = (L0+L1 t) Phi' + L2 Phi, Phi = J^3 v0 (linear in e1, e2, L0, L1, L2). The program grow.cpp can see the opening only if p, w are in F_P."""
def solve(M,P):     # augmented matrix; returns the unique solution or None
    M=[[x%P for x in r] for r in M]; n=len(M[0])-1; r=0; piv=[]
    for c in range(n+1):
        p=next((i for i in range(r,len(M)) if M[i][c]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; k=pow(M[r][c],-1,P); M[r]=[x*k%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]: k=M[i][c]; M[i]=[(x-k*y)%P for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    if n in piv: return None
    if len(piv)<n: return 'not unique'
    return [M[i][n] for i in range(n)]
def mul(a,b,P):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%P
    return r
J=lambda f,P:[0]+[c*pow(i+1,-1,P)%P for i,c in enumerate(f)]
D=lambda f,P:[i*c%P for i,c in enumerate(f)][1:]
for P in (17,19,23,29,31,37,41,43,47,53):
    for fam in ('I beta','II alpha'):
        for k in range(1,P):
            half=pow(2,-1,P)
            if fam=='I beta':
                if (64*k**5-276*k**4+384*k**3-89*k**2-160*k+62)%P: continue
                h=mul([-k,1],mul([0,0,1],mul([-1,1],[-1,1],P),P),P); num,den=24*k*k-24*k-12,8*k**3-11*k*k
            else:
                if (216*k**5-738*k**4+723*k**3+72*k**2-346*k+48)%P: continue
                h=J(mul([-k,1],mul([0,1],mul([-1,1],[-half,1],P),P),P),P); num,den=72*k**3-108*k*k+12*k+12,6*k**4-10*k**3+3*k*k
            if den%P==0: print(P,fam,k,'den = 0'); continue
            e=num*pow(den,-1,P)%P; h=h+[0]*(6-len(h)); v=[0,1]+[e*h[j]*pow(j-1,-1,P)%P for j in range(2,6)]
            F=J(J(J(v,P),P),P); F1=D(F,P); F2=D(F1,P); F3=D(F2,P); pad=lambda f:(f+[0]*12)[:12]
            B=[ (x-2*y)%P for x,y in zip(pad([0]+F3),pad(F2))]; sh=lambda f,s:pad([0]*s+f)      # g*B, g = t^2-e1 t+e2
            M=[[-sh(B,1)[i],B[i],-pad(F1)[i],-sh(F1,1)[i],-pad(F)[i],-sh(B,2)[i]] for i in range(12)]
            s=solve(M,P)
            if s is None or s=='not unique': print(P,fam,k,'no solution' if s is None else s); continue
            r=[x for x in range(P) if (x*x-s[0]*x+s[1])%P==0]; print('P',P,fam,'parameter',k,' roots p, w in F_P:',r)
