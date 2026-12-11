"""Write the Singular scripts of check B, parts (c) and (e), from my own polynomials (mk_system.py output).

Usage: python mk_sing.py my_polys.txt b1_e.txt PRIME [PRIME ...]
Writes
  r1_cert.sing        over Q: Sylvester matrix of D_Y(X) (degree 2 in X) and Delta (degree 4 in X), its
                      determinant, the cofactors u, v with u*Xr + v*V = det, comparison with Singular's
                      resultant and with the author's R1_Q.txt.
  modp_<P>.sing       modulo P: I' = <W, D, E, R1>, standard basis, the membership tests e^2 m^6, e m^6,
                      e^2 m^5, saturation by m, b-eliminants, comparison with e mod P.
All coefficients are reduced modulo P in Python before they are written (the modular scripts).
"""
import sys
import sympy as S

X, Y, c, b = S.symbols('X Y c b')
polys = {}
for line in open(sys.argv[1]):
    name, p = line.split(' ', 1)
    polys[name] = S.Poly(S.sympify(p.replace('^', '**')), X, Y, c, b)
eco = [int(x) for x in open(sys.argv[2]).read().split()]
lcD = S.Poly(S.Poly(polys['Ds'].as_expr(), Y).LC(), X, Y, c, b)


def sing(P, mod=None):
    out = []
    for mon, co in P.terms():
        co = int(co)
        if mod:
            co %= mod
            if co == 0:
                continue
        m = '*'.join('%s^%d' % (v, e) for v, e in zip('XYcb', mon) if e)
        out.append('%d%s' % (co, ('*' + m) if m else ''))
    s = '+'.join(out) if out else '0'
    return s.replace('+-', '-')


def epoly(mod=None):
    out = []
    for i, co in enumerate(eco):
        if mod:
            co %= mod
        if co:
            out.append('%d*b^%d' % (co, i) if i else '%d' % co)
    return '+'.join(out).replace('+-', '-')


# ---- (c) over Q
with open('r1_cert.sing', 'w') as fh:
    fh.write('LIB "matrix.lib";\nring r=0,(X,Y,c,b),dp;\noption(redSB);\n')
    fh.write('poly Xr=%s;\npoly V=%s;\n' % (sing(polys['Xr']), sing(polys['V'])))
    fh.write('''
int t0=timer;
matrix cx=coeffs(Xr,X); matrix cv=coeffs(V,X);
"deg_X Xr, V:", deg(Xr,intvec(1,0,0,0)), deg(V,intvec(1,0,0,0)), nrows(cx), nrows(cv);
// Sylvester matrix, columns X^5..X^0; rows X^3 Xr, X^2 Xr, X Xr, Xr, X V, V
matrix S[6][6];
int i,j;
for(i=1;i<=4;i++){ for(j=0;j<=2;j++){ S[i,6-(4-i)-j]=cx[j+1,1]; } }
for(j=0;j<=4;j++){ S[5,6-1-j]=cv[j+1,1]; S[6,6-j]=cv[j+1,1]; }
// check rows: sum_j S[i][j] X^(6-j) equals the row polynomials
list rp=X^3*Xr,X^2*Xr,X*Xr,Xr,X*V,V;
for(i=1;i<=6;i++){ poly s=0; for(j=1;j<=6;j++){ s=s+S[i,j]*X^(6-j); } if(s!=rp[i]){"ROW MISMATCH",i;} kill s; }
"Sylvester rows checked";
// cofactors along the last column
list C;
for(i=1;i<=6;i++){
  intvec rr; int k=0;
  for(j=1;j<=6;j++){ if(j!=i){ k++; rr[k]=j; } }
  C[i]=(-1)^(i+6)*det(submat(S,rr,intvec(1,2,3,4,5)));
  kill rr; kill k;
}
poly u=C[1]*X^3+C[2]*X^2+C[3]*X+C[4];
poly v=C[5]*X+C[6];
poly R=u*Xr+v*V;
"R = u*Xr+v*V free of X:", deg(R,intvec(1,0,0,0))==0, " terms:", size(R);
poly dS=det(S);
"det(S) == u*Xr+v*V:", dS==R;
poly Rs=resultant(Xr,V,X);
"Singular resultant == det(S) up to sign:", (Rs==dS) or (Rs==-dS);
string s=read("R1_Q.txt");
execute("poly Ra="+s+";");
"author R1_Q.txt == det(S) up to sign:", (Ra==dS) or (Ra==-dS), " terms:", size(Ra);
"time (s):", timer-t0;
"R1CERT_DONE";
quit;
''')

# ---- (e) modulo primes
for P in map(int, sys.argv[3:]):
    with open('modp_%d.sing' % P, 'w') as fh:
        fh.write('LIB "elim.lib";\nring r1=%d,(X,Y,c,b),dp;\n' % P)
        for name in ('W', 'Ds', 'Es', 'Xr', 'V'):
            fh.write('poly %s=%s;\n' % (name, sing(polys[name], P)))
        fh.write('poly lcD=%s;\npoly e=%s;\n' % (sing(lcD, P), epoly(P)))
        fh.write('''
int t0=timer;
poly R1=resultant(Xr,V,X);
"R1 terms:", size(R1);
ring r2=%d,(Y,c,b),dp;
option(redSB);
poly W=imap(r1,W); poly Ds=imap(r1,Ds); poly Es=imap(r1,Es); poly R1=imap(r1,R1);
poly lcD=imap(r1,lcD); poly e=imap(r1,e);
poly m=c*Y*(Y-c)*lcD;
ideal Ip=W,Ds,Es,R1;
ideal G=std(Ip);
"I': size of standard basis", size(G), " dim", dim(G), " vdim", vdim(G);
"e^2 m^6 in I':", reduce(e^2*m^6,G)==0;
"e m^6 in I':", reduce(e*m^6,G)==0;
"e^2 m^5 in I':", reduce(e^2*m^5,G)==0;
"e m^5 in I':", reduce(e*m^5,G)==0;
// b-eliminant of I'
ideal E0=eliminate(G,Y*c);
"I' cap F_p[b]: generators", size(E0), " degree", deg(E0[1]);
// saturation by m
list L=sat_with_exp(Ip,m);
ideal Is=std(L[1]);
"saturation exponent", L[2], " vdim(I':m^inf)", vdim(Is), " dim", dim(Is);
ideal Eb=eliminate(Is,Y*c);
poly g=Eb[1];
"b-eliminant g of I':m^inf: degree", deg(g);
poly sq=g/gcd(g,diff(g,b));
"squarefree part degree", deg(sq);
"e mod p degree", deg(e), " e squarefree:", deg(gcd(e,diff(e,b)))==0;
"sqfree(g) divides e:", reduce(e,std(sq))==0, "  e divides sqfree(g):", reduce(sq,std(e))==0;
"time (s):", timer-t0;
"MODP_DONE";
quit;
''' % P)
print('written')
