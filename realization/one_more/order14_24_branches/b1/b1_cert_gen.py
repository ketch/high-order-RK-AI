"""b1_cert_gen.py CHAR GBFILE R N CHECK TAG > TAG.sing

Writes a Singular script that tests e(b)^R * m^N in I' = <S0>, where S0 (file GBFILE) is the
dehomogenized Groebner basis of I' in Q[Y,c,b] (degrevlex), e = b1_e.txt, m = c Y (Y-c) lc_Y(D)
(lcD.txt).  CHAR = 0 for Q, or a prime for the modular dry run.

The product is formed in the quotient algebra by Horner's rule: every step is one normal form of
x*f (x a variable, f already reduced) followed by sums of reduced polynomials with constant
coefficients, so no large product is ever expanded.  If CHECK = 1, each step r = reduce(x*f, S0)
is also checked by reduce(x*f - r, S0) == 0, which proves x*f - r in <S0> whatever Singular's
normalization of normal forms is (a zero result of reduce proves membership in <S0> for any
generating set).  So, with CHECK = 1, a final value 0 proves e^R m^N in <S0> = I' using only
S0 subset of I' (the dehomogenized elements of G, G subset of homog(I')), not the Groebner
property of S0.
"""
import sys
char, gbfile, R, N, check, tag = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
e = list(map(int, open('b1_e.txt').read().split()))
es = '+'.join('(%d)*b^%d' % (c, i) for i, c in enumerate(e) if c)
lcD = open('lcD.txt').read().strip()
assert '(' not in lcD
s = f'''ring r1={char},(Y,c,b),dp;
option(redSB);
int t=rtimer; int t0=rtimer;
execute("ideal S0=" + read("{gbfile}") + ";");
attrib(S0,"isSB",1);
"read seconds", rtimer-t, "size", size(S0);
int CHECK={check}; int nsteps=0; int nchk=0;
proc mx(poly x, poly f)
{{
  poly r = reduce(x*f, S0);
  if (CHECK) {{ if (reduce(x*f - r, S0) != 0) {{ "EXACTNESS CHECK FAILED"; ERROR("exactness check failed"); }} nchk++; }}
  nsteps++;
  return(r);
}}
poly e={es};
poly lcD={lcD};
// multiply the reduced f by e(b): Horner in b
proc mulE(poly f)
{{
  matrix Ce = coeffs(e, b);
  int k = nrows(Ce);
  poly acc = Ce[k,1]*f;
  for (k = nrows(Ce)-1; k >= 1; k--) {{ acc = mx(b, acc) + Ce[k,1]*f; }}
  return(acc);
}}
// multiply the reduced f by m = c*Y*(Y-c)*lcD
proc mulM(poly f)
{{
  int j; int k;
  matrix Cl = coeffs(lcD, b);
  list Fc; Fc[1] = f;
  for (k = 2; k <= 7; k++) {{ Fc[k] = mx(c, Fc[k-1]); }}   // Fc[k] = NF(c^(k-1) f)
  poly acc = 0; poly pj; matrix Cc;
  for (j = nrows(Cl); j >= 1; j--)
  {{
    if (j < nrows(Cl)) {{ acc = mx(b, acc); }}
    pj = Cl[j,1];
    if (pj != 0) {{ Cc = coeffs(pj, c); for (k = 1; k <= nrows(Cc); k++) {{ acc = acc + Cc[k,1]*Fc[k]; }} }}
  }}
  poly a2 = mx(Y, acc);                  // Y*lcD*f
  poly a3 = mx(Y, a2) - mx(c, a2);       // (Y-c)*Y*lcD*f
  poly a4 = mx(c, a3);                   // c*(Y-c)*Y*lcD*f
  return(a4);
}}
// sanity: lcD reassembled
matrix Cl0 = coeffs(lcD, b); poly chk = 0; int jj;
for (jj = 1; jj <= nrows(Cl0); jj++) {{ chk = chk + Cl0[jj,1]*b^(jj-1); }}
"lcD reassembled:", chk == lcD; "max c-degree of lcD <= 6:", deg(subst(lcD,b,1)) <= 6;
poly f = 1; int i;
for (i = 1; i <= {R}; i++) {{ t=rtimer; f = mulE(f); "times e:", i, "seconds", rtimer-t, "steps", nsteps, "zero", f==0; }}
for (i = 1; i <= {N}; i++) {{ t=rtimer; f = mulM(f); "times m:", i, "seconds", rtimer-t, "steps", nsteps, "zero", f==0; }}
"checked steps", nchk, "of", nsteps;
"RESULT: e^{R} m^{N} in I':", f == 0, "total seconds", rtimer-t0;
if (f != 0) {{ "terms of the normal form", size(f); }}
quit;
'''
open(tag + '.sing', 'w').write(s)
