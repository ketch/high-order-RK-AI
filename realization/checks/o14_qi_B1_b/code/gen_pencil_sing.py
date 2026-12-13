# Generate Singular scripts for the exceptional II-beta pencils (exact over Q, with k as a variable and its
# defining polynomial in the ideal): code/pen_<case>_<task>.sing.
# Tasks: Ecoef (E vanishes identically in D), rank2 (all 3x3 minors of rows 3..6), zeroD, zeroT, piv1..piv3
# (later pivot charts with the scale equations), piv0g<i> (first pivot restricted to a small factor g_i(a) of
# Lambda, read from work/pencil_<case>_factors.txt). Saturations: guards D, t_j, c, t_j - D u_j, D - X, t_j - X u_j,
# the pivot pi_j, and the opening-rank ideal Jrc. Prints whether the result is empty; else its primes.
import sys, os
cases = {'5_6': ('6*k-5', '0'), '3_2': ('2*k-3', '2'), 'quad': ('9*k^2-23*k+15', '5-3*k')}
W0 = [54, -675, 3300, -7425, 7722, -3003]
WJ = [1512, -25200, 138600, -332640, 360360, -144144]
WF = [-3024, 75600, -554400, 1663200, -2162160, 1009008]
def header(case):
    kp, Xs = cases[case]
    s = f'''LIB "elim.lib"; LIB "primdec.lib";
ring r = 0, (k, a, D, c), dp;
short = 0;
ideal KP = std(ideal({kp}));
poly X = {Xs};
poly ph = 6*k^2 - 15*k + 10;
'''
    for j in range(1, 6):
        s += f'poly F{j} = reduce(k^{j} - k^3*ph, KP);\n'
    s += 'poly A1 = 1; poly P1 = 0;\n'
    for j in range(1, 6):
        s += f'poly A{j+1} = reduce(X*A{j}, KP); poly P{j+1} = reduce(X*P{j} + F{j}, KP);\n'
    for j in range(1, 7):
        s += f'poly n{j} = a*A{j} + P{j};\n'
    s += '''matrix OP[3][4] = F1, F2, F3, F4, n1, n2, n3, n4, n2/2, n3/3, n4/4, n5/5;
ideal Jrc = reduce(minor(OP, 3), KP);
proc sat1(ideal I, ideal J) { def S = sat(I, J); if (typeof(S) == "list") { return(S[1]); } return(S); }
proc inid(ideal J, ideal P) { ideal Ps = std(P); int i; for (i = 1; i <= ncols(J); i++) { if (reduce(J[i], Ps) != 0) { return(0); } } return(1); }
proc report(ideal I, string name) {
  ideal G = std(I);
  if (G[1] == 1) { print(name + ": EMPTY (ideal = 1)"); return(); }
  print(name + ": dim " + string(dim(G)) + ", vdim " + string(vdim(G)));
  list L = minAssGTZ(I);
  int i;
  for (i = 1; i <= size(L); i++) {
    ideal P = std(L[i]);
    poly ea = eliminate(P, k*D*c)[1];
    print("  prime " + string(i) + ": dim " + string(dim(P)) + ", vdim " + string(vdim(P)) + ", a-eliminant degree " + string(deg(ea)) + ", Jrc vanishes: " + string(inid(Jrc, P)));
    if (deg(ea) <= 6) { print("    a-eliminant: " + string(ea)); }
    print("    generators: " + string(P));
  }
}
'''
    rows = {}
    for j in range(3, 7):
        rows[j] = [f'{j*(j-1)}*D*n{j-2} - {j*(j+1)}*n{j-1}', f'{j}*D*n{j-1} - {j+1}*n{j}', f'-n{j}',
                   f'-{j*(j+1)}*D*n{j-1} + {(j+1)*(j+2)}*n{j}']
    s += 'matrix M[4][4] = ' + ', '.join(', '.join(rows[j]) for j in range(3, 7)) + ';\n'
    s += 'poly Efull = reduce(det(M), KP);\n'
    choices = [[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]]
    for ci, ch in enumerate(choices):
        s += f'matrix M{ci}[3][4] = ' + ', '.join(f'M[{r},{cc}]' for r in ch for cc in range(1, 5)) + ';\n'
        s += f'matrix C{ci}a[3][3] = ' + ', '.join(f'M{ci}[{r},{cc}]' for r in range(1, 4) for cc in [2, 3, 4]) + ';\n'
        s += f'matrix C{ci}b[3][3] = ' + ', '.join(f'M{ci}[{r},{cc}]' for r in range(1, 4) for cc in [1, 3, 4]) + ';\n'
        s += f'matrix C{ci}c[3][3] = ' + ', '.join(f'M{ci}[{r},{cc}]' for r in range(1, 4) for cc in [1, 2, 4]) + ';\n'
        s += f'matrix C{ci}d[3][3] = ' + ', '.join(f'M{ci}[{r},{cc}]' for r in range(1, 4) for cc in [1, 2, 3]) + ';\n'
        s += f'poly t{ci} = reduce(det(C{ci}a), KP); poly s{ci} = reduce(-det(C{ci}b), KP); poly b{ci} = reduce(det(C{ci}c), KP); poly u{ci} = reduce(-det(C{ci}d), KP);\n'
        s += f'poly pi{ci} = u{ci};\n'
        s += f'poly V{ci} = 2*D*t{ci}; poly N0{ci} = 2*(3*(D*u{ci} + t{ci}) - D*s{ci})*n1 + (b{ci} - 3*(4*u{ci} - s{ci}))*n2;\n'
        s += f'poly P{ci}s = ' + ' + '.join(f'({W0[i]})*c^{i+1}*V{ci}*n{i+1}' for i in range(6)) + f' - N0{ci};\n'
        s += f'poly J{ci}s = ' + ' + '.join(f'({WJ[i]})*c^{i+1}*V{ci}*n{i+1}' for i in range(6)) + ';\n'
        s += f'poly f{ci}s = ' + ' + '.join(f'({WF[i]})*c^{i+1}*V{ci}*n{i+1}' for i in range(6)) + ';\n'
        s += (f'poly Q{ci}s = D*(c*t{ci}*J{ci}s + (s{ci} - 2*u{ci})*N0{ci} + (u{ci} - c*t{ci})*f{ci}s/56) - 2*t{ci}*N0{ci}'
              f' - (2*(s{ci} - 3*u{ci}) + b{ci})*V{ci}*n1;\n')
        s += f'P{ci}s = reduce(P{ci}s, KP); Q{ci}s = reduce(Q{ci}s, KP);\n'
        s += f'poly gd{ci} = D*t{ci}*c*(t{ci} - D*u{ci})*(D - X)*(t{ci} - X*u{ci})*pi{ci};\n'
    return s
tasks = {}
tasks['Ecoef'] = '''matrix CE = coeffs(Efull, D);
ideal IE = KP;
int ii; for (ii = 1; ii <= nrows(CE); ii++) { IE = IE + CE[ii, 1]; }
report(IE, "E vanishes identically in D");
'''
tasks['rank2'] = '''ideal I = KP + minor(M, 3);
I = sat1(I, ideal(D));
report(I, "rank <= 2 of rows 3..6 (saturated by D)");
I = sat1(I, Jrc);
report(I, "  ... after saturation by the opening-rank ideal");
'''
z = ', '.join(f"-{j*(j+1)}*n{j-1}, -{j+1}*n{j}, -n{j}, {(j+1)*(j+2)}*n{j}" for j in range(2, 7))
tasks['zeroD'] = f'''matrix Z[5][4] = {z};
ideal I = KP + minor(Z, 4);
report(I, "zero double node D = 0");
I = sat1(I, Jrc);
report(I, "  ... after saturation by the opening-rank ideal");
'''
zt = ', '.join(f"{j}*D*n{j-1} - {j+1}*n{j}, -n{j}, -{j*(j+1)}*D*n{j-1} + {(j+1)*(j+2)}*n{j}" for j in range(2, 7))
tasks['zeroT'] = f'''matrix Z[5][3] = {zt};
ideal I = KP + minor(Z, 3);
I = sat1(I, ideal(D*(D - X)));
report(I, "zero simple node T = 0 (saturated by D (D - X))");
I = sat1(I, Jrc);
report(I, "  ... after saturation by the opening-rank ideal");
'''
for j in (1, 2, 3):
    prev = ', '.join(f'pi{i}' for i in range(j))
    tasks[f'piv{j}'] = f'''ideal I = KP + ideal(Efull, {prev}, P{j}s, Q{j}s);
I = sat1(I, ideal(gd{j}));
report(I, "pivot chart {j} with earlier pivots zero, scale equations, guards saturated");
I = sat1(I, Jrc);
report(I, "  ... after saturation by the opening-rank ideal");
'''
os.makedirs('code', exist_ok=True)
for case in cases:
    h = header(case)
    for t_, body in tasks.items():
        open(f'code/pen_{case}_{t_}.sing', 'w').write(h + body + 'quit;\n')
    # first pivot restricted to the small factors of Lambda
    fn = f'work/pencil_{case}_factors.txt'
    if os.path.exists(fn):
        for i, line in enumerate(open(fn)):
            parts = line.split()
            cf = parts[1:]
            if len(cf) - 1 > 14:
                continue
            g = ' + '.join(f'({c_})*a^{d}' for d, c_ in enumerate(cf))
            body = f'''ideal I = KP + ideal({g}, Efull, P0s, Q0s);
I = sat1(I, ideal(gd0));
report(I, "first pivot over the factor of degree {len(cf)-1} (multiplicity {parts[0]}), guards saturated");
I = sat1(I, Jrc);
report(I, "  ... after saturation by the opening-rank ideal");
'''
            open(f'code/pen_{case}_piv0g{i}.sing', 'w').write(h + body + 'quit;\n')
print('ok')
