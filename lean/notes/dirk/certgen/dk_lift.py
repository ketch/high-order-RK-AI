# usage: python3 dk_lift.py M  -> writes sM.sing computing lifts; prints nothing
import sys
M=int(sys.argv[1])
pi0 = '*'.join(f'(T+{i})' for i in range(M)) or '1'
def pit(t):
    s='*'.join(f'(T+{i})' for i in range(t,M)); return s or '1'
B=['b0','b1','b2','b3']
N = f'(b0-(sg+1)*mu-mu*T)*{pi0}' + ''.join(f' + {B[t]}*xi^{t}*{pit(t)}' for t in range(1,M+1))
pw = {2:(2,4),3:(2,5)}[M]
tg = [('mu',2,pw[1]),('b0',2,pw[1])] + [(B[t],2+t,pw[1]) for t in range(1,M+1)]
lines=[f'''ring R = 0,(kp,lamp,mu,b0,b1,b2,b3,xi,sg,T),dp;
poly e = (sg+1)*kp - lamp;
poly N = {N};
poly N1 = subst(N,T,T+1);
poly E = xi*N1*(kp*T+e) - (kp*N+mu*{pi0}*(kp*T+e))*(T+{M})*(kp*T+kp+e);
matrix Cf = coeffs(E,T);
ideal I; int i; for (i=1; i<=nrows(Cf); i++) {{ I[i] = Cf[i,1]; }}
print("NI "+string(ncols(I)));
matrix L; int r;''']
for (v,a,b) in tg:
    lines.append(f'L = lift(I, kp^{a}*{v}*xi^{b}); for (r=1; r<=nrows(L); r++) {{ print("LIFT {v} "+string(r)+" "+string(L[r,1])); }}')
# step 3: F with kp=0
lines.append(f'''poly F = xi*N + lamp*mu*(T-1)*{pi0};
matrix Cg = coeffs(F,T);
ideal I3; for (i=1; i<=nrows(Cg); i++) {{ I3[i] = Cg[i,1]; }}
print("NI3 "+string(ncols(I3)));
poly F0 = subst(F,mu,0); matrix Cg0 = coeffs(F0,T); ideal I30; for (i=1; i<=nrows(Cg0); i++) {{ I30[i] = Cg0[i,1]; }}
poly Fl = subst(F,lamp,xi); matrix Cgl = coeffs(Fl,T); ideal I3l; for (i=1; i<=nrows(Cgl); i++) {{ I3l[i] = Cgl[i,1]; }}
print("NI30 "+string(ncols(I30))+" NI3l "+string(ncols(I3l)));''')
for t in range(0,M+1):
    lines.append(f'L = lift(I30, xi^{t+1}*{B[t]}); for (r=1; r<=nrows(L); r++) {{ print("LIFT0 {B[t]} "+string(r)+" "+string(L[r,1])); }}')
lines.append(f'L = lift(I3l, xi*(b0-(sg+2)*mu)); for (r=1; r<=nrows(L); r++) {{ print("LIFTL b0 "+string(r)+" "+string(L[r,1])); }}')
for t in range(1,M+1):
    lines.append(f'L = lift(I3l, xi^{t+1}*{B[t]}); for (r=1; r<=nrows(L); r++) {{ print("LIFTL {B[t]} "+string(r)+" "+string(L[r,1])); }}')
lines.append('quit;')
open(f's5_{M}.sing','w').write('\n'.join(lines))
