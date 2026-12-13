# Generate the Singular scripts code/sing_<case>.sing (exact finite sets on the ordinary II-beta chart).
# Each script reads work/defs.sing (exported by export_sing.jl), builds the case ideal, saturates by the basic
# guards, and classifies every minimal associated prime: does the opening-rank ideal Jrc vanish on it? the
# exceptional-shape ideal (n_1..n_6)? Prints k- and X-eliminants of each prime.
hdr = '''LIB "elim.lib"; LIB "primdec.lib";
ring r = 0, (k, X, D), dp;
execute(read("work/defs.sing"));
matrix OP[3][4] = F1, F2, F3, F4, n1, n2, n3, n4, n2/2, n3/3, n4/4, n5/5;
ideal Jrc = minor(OP, 3);
ideal Nid = n1, n2, n3, n4, n5, n6;
proc sat1(ideal I, poly g) { def S = sat(I, ideal(g)); if (typeof(S) == "list") { return(S[1]); } return(S); }
proc inid(ideal J, ideal P) { ideal Ps = std(P); int i; for (i = 1; i <= ncols(J); i++) { if (reduce(J[i], Ps) != 0) { return(0); } } return(1); }
proc report(ideal I, string name) {
  ideal G = std(I);
  print(name + ": dim " + string(dim(G)) + ", vdim " + string(vdim(G)));
  if (dim(G) < 0) { print("  empty"); return(); }
  list L = minAssGTZ(I);
  int i;
  for (i = 1; i <= size(L); i++) {
    ideal P = std(L[i]);
    poly ek = eliminate(P, X*D)[1];
    poly eX = eliminate(P, k*D)[1];
    print("  prime " + string(i) + ": dim " + string(dim(P)) + ", vdim " + string(vdim(P)) + ", k-eliminant degree " + string(deg(ek)) + ", X-eliminant degree " + string(deg(eX)) + ", Jrc vanishes: " + string(inid(Jrc, P)) + ", (n) vanishes: " + string(inid(Nid, P)));
    if (deg(ek) <= 4) { print("    k-eliminant: " + string(ek)); }
    if (deg(eX) <= 4) { print("    X-eliminant: " + string(eX)); }
  }
}
poly gd = k*(k-1)*X*dl;
'''
def row_M(j):   # rows 3..6 in (T, s, beta, 1)
    return [f"{j*(j-1)}*D*n{j-2} - {j*(j+1)}*n{j-1}" if j >= 3 else None,
            f"{j}*D*n{j-1} - {j+1}*n{j}", f"-n{j}", f"-{j*(j+1)}*D*n{j-1} + {(j+1)*(j+2)}*n{j}"]
cases = {}
M4 = ', '.join(', '.join(row_M(j)) for j in range(3, 7))
cases['rank2'] = f'''matrix M[4][4] = {M4};
ideal I = minor(M, 3);
I = sat1(I, gd*D);
report(I, "rank <= 2 of rows 3..6 (saturated by k(k-1) X delta D)");
'''
cases['Ecoef'] = '''ideal I = E0, E1, E2, E3;
I = sat1(I, gd);
report(I, "common zeros of the four coefficients of E (saturated by k(k-1) X delta)");
'''
cases['rank1'] = '''ideal I = 6*n2*n2 - 5*n3*n1, 8*n2*n3 - 6*n4*n1, 10*n2*n4 - 7*n5*n1, 12*n2*n5 - 8*n6*n1;
I = sat1(I, gd*n1*n2*n3*n4*n5*n6);
report(I, "rank one: 2j n2 n_{j-1} = (j+2) n_j n1, j=3..6 (saturated by guards and n_1...n_6)");
'''
z = ', '.join(f"-{j*(j+1)}*n{j-1}, -{j+1}*n{j}, -n{j}, {(j+1)*(j+2)}*n{j}" for j in range(2, 7))
cases['zeroD'] = f'''matrix M[5][4] = {z};
ideal I = minor(M, 4);
I = sat1(I, gd);
report(I, "zero double node D = 0: 4x4 minors of rows 2..6 in (T, s, beta, 1) (saturated by k(k-1) X delta)");
'''
zt = ', '.join(f"{j}*D*n{j-1} - {j+1}*n{j}, -n{j}, -{j*(j+1)}*D*n{j-1} + {(j+1)*(j+2)}*n{j}" for j in range(2, 7))
cases['zeroT'] = f'''matrix M[5][3] = {zt};
ideal I = minor(M, 3);
I = sat1(I, gd*D);
report(I, "zero simple node T = 0: 3x3 minors of rows 2..6 in (s, beta, 1) (saturated by k(k-1) X delta D)");
'''
for c, body in cases.items():
    open(f'code/sing_{c}.sing', 'w').write(hdr + body + 'quit;\n')
print('ok')
