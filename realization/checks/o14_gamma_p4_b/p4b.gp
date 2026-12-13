\\ Checker B, order 14 / 24 stages, gamma family P4: own code (PARI/GP, run through cypari2 by run.py).
\\ Polynomials of V_7 = t*P_6 are row vectors of length 7 (coefficients of t^1..t^7).
\\ Variable priorities: x (polynomials in a root y' or Y2) > t > pv (parameter w, mu, nu) > th (field L).
t; pv = varlower("pv"); th = varlower("th");
if (variables(x + t + pv + th) != [x, t, pv, th], error("variable priorities"));

\\ ---------------- linear algebra on V_7
Tm(f) = if (f[7] != 0, error("Tm: degree > 7")); concat([0], f[1..6]);
Jm(f) = { my(g = vector(7)); if (f[7] != 0, error("Jm: degree > 7")); for (j = 1, 6, g[j+1] = f[j] / (j+1)); g; }
Dm(f) = { my(g = vector(7)); if (f[1] != 0, error("Dm: not in t^2P")); for (j = 2, 7, g[j-1] = j * f[j]); g; }
BM = matrix(7, 7, i, j, i! * j! / (i+j+1)!);          \\ B(t^i, t^j) = i! j!/(i+j+1)!
Bf(f, g) = (f * BM * g~);
Ek(j) = vector(7, i, i == j);
\\ annihilator in V_6 (dim 6) of a list S of vectors of V_7: basis as a list of vectors of V_7 (t^7 coefficient 0)
annV6(S) = { my(M = matrix(#S, 6, a, i, Bf(Ek(i), S[a])), Kr = matker(M));
  vector(#Kr, c, concat(Vec(Kr[, c]), [0])); }
\\ annihilator in V_7 of a list S of vectors of V_6 (or V_7)
annV7(S) = { my(M = matrix(#S, 7, a, i, Bf(S[a], Ek(i))), Kr = matker(M)); vector(#Kr, c, Vec(Kr[, c])); }
cols(S) = matconcat(vector(#S, a, S[a]~));
rk(S) = matrank(cols(S));
polvec(P) = { my(v = vector(7)); if (polcoef(P, 0, t) != 0 || poldegree(P, t) > 7, error("polvec")); for (j = 1, 7, v[j] = polcoef(P, j, t)); v; }
vecpol(v) = sum(j = 1, 7, v[j] * t^j);

KV = [1, -27, 225, -825, 1485, -1287, 429];            \\ K = t - 27t^2 + ... + 429 t^7
kt(z) = 1 - 27*z + 225*z^2 - 825*z^3 + 1485*z^4 - 1287*z^5 + 429*z^6;     \\ K/t
f4(z) = 8*z^4 - 48*z^3 + 109*z^2 - 105*z + 35;
\\ P(x) = t (K/t (t) - K/t (x)) / (t - x): equals K/(t - Y2) at a root Y2 of K/t
mkPX() = { my(c = [1, -27, 225, -825, 1485, -1287, 429], v = vector(7));   \\ c[m+1] = coefficient of z^m in K/t
  for (i = 0, 5, v[i+1] = sum(m = i+1, 6, c[m+1] * x^(m-1-i))); v; };
PX = mkPX();
\\ adjugate by cofactors (no division)
adjug(M) = { my(n = matsize(M)[1]); matrix(n, n, i, j, (-1)^(i+j) * matdet(vecextract(M, setminus([1..n], [j]), setminus([1..n], [i])))); };

\\ ---------------- the field L = Q(y, Y) of degree 24
setupL() = {
  my(R, Tabs, a, kk, P, T2, bb, yA, YA);
  R = rnfequation(f4(th), kt(pv), 1); Tabs = R[1]; a = R[2]; kk = R[3];   \\ root of Tabs = Y + kk*y, a = y
  P = polredbest(Tabs, 1); T2 = P[1]; bb = lift(P[2]);                     \\ old root = bb(new root)
  yA = subst(lift(a), pv, bb) % T2; YA = (bb - kk * yA) % T2;
  T24 = subst(T2, pv, th);
  yv = Mod(subst(yA, pv, th), T24); Yv = Mod(subst(YA, pv, th), T24);
  if (poldegree(T24) != 24 || !polisirreducible(T24), error("T24"));
  if (f4(yv) != 0 || kt(Yv) != 0, error("y, Y"));
  if (polcoef(T24, 24) != 1, error("T24 not monic"));
};

\\ ---------------- P4 data in L
setupP4() = {
  my(kv, cs, qq, gens, Vs, Kd);
  kv = -(8*yv^3 - 36*yv^2 + 49*yv - 21) / 7; cs = Yv / yv;
  qq = (t/cs) * (t/cs - 1) * (t/cs - 1/2) * (t/cs - kv);                  \\ q(t/c)
  bvec = polvec((t - Yv) * qq);
  \\ P4 conditions in the unscaled variable: int_0^Y g = 0 for g in V + tV + JV, V = <J q(t/c), b>
  Vs = [Jm(polvec(qq)), bvec];
  gens = concat([Vs, apply(Tm, Vs), apply(Jm, Vs)]);
  for (a = 1, #gens, if (subst(vecpol(Jm(gens[a])), t, Yv) != 0, error("P4 condition")));
  \\ K annihilates V_6
  for (i = 1, 6, if (Bf(Ek(i), KV) != 0, error("K")));
  \\ w*: B(f, w*) = f(Y) on V_7
  my(M = matrix(7, 6, i, j, BM[i, j]), rhs = vector(7, i, Yv^i)~, s = matinverseimage(M, rhs));
  if (#s == 0 || M * s != rhs, error("w*"));
  wst = concat(Vec(s), [0]);
  if (kt(1 - Yv) != 0, error("1-Y not a root of K/t"));
  Kd = polvec(vecpol(KV) / (t - (1 - Yv)));
  if (rk([wst, Kd]) != 1, error("w* not prop. to K/(t-(1-Y))"));
  print("L: degree 24, T24 irreducible; f4(y) = 0, K/t(Y) = 0; P4 conditions hold; K annihilates V_6; ",
        "w* exists and is proportional to K/(t-(1-Y)); K/t(1-Y) = 0");
};

\\ ---------------- the three right-end tests; each returns [verdict, detail]
\\ testA on the right U' (list of 2 vectors)
testA(Up) = {
  my(c1 = Up[1][1], c2 = Up[2][1], g, v0, r);
  if (c1 == 0 && c2 == 0, return(["EXAMINE", "U' in t^2P"]));
  g = c2 * Up[1] - c1 * Up[2]; v0 = Dm(g);
  if (v0[7] != 0, error("v0"));
  r = rk([Up[1], Up[2], v0, Tm(v0)]);
  [if (r <= 3, "FITS", "fails"), r];
};
\\ testB on the left (U, U7), Lemmas 1, 2 of [N3]; exclusion certificate: lc(quad) != 0 and
\\ Res(quad, D) != 0, D a random combination of the 5x5 minors of [u_p, J u_s, K, J u_p, t u_p],
\\ u_s, u_p from a random combination of the columns of adj(M(x)).
testB(U, U7, tries = 6) = {
  my(u1 = U[1], u2 = U[2], U7m = cols(U7), I, Pr, Mx, quad, adj, av, us, up, D5, mins, D, res, g);
  if (matrank(U7m) != 5, error("dim U7"));
  if (matrank(cols(concat(U7, [u1, u2, Tm(u1), Tm(u2), Jm(u1), Jm(u2), KV]))) != 5, error("vectors not in U7"));
  I = matindexrank(U7m)[1]; if (#I != 5, error("I"));
  Pr = (v -> vector(5, a, v[I[a]])~);
  Mx = matconcat([Pr(Tm(u1) - x*u1), Pr(Tm(u2) - x*u2), Pr(Jm(u1)), Pr(Jm(u2)), Pr(KV)]);
  quad = matdet(Mx);
  if (quad == 0, return(["EXAMINE", "quadratic identically 0"]));
  if (poldegree(quad, x) != 2, return(["EXAMINE", Str("degree of the quadratic ", poldegree(quad, x))]));
  adj = adjug(Mx); if (Mx * adj != quad * matid(5), error("adjugate"));
  for (tr = 1, tries,
    av = adj * vector(5, a, random(201) - 100)~;
    us = av[1]*u1 + av[2]*u2; up = av[3]*u1 + av[4]*u2;
    D5 = cols([up, Jm(us), KV, Jm(up), Tm(up)]);
    mins = [matdet(vecextract(D5, S, [1..5])) | S <- forsubset_list(7, 5)];
    D = sum(a = 1, #mins, (random(201) - 100) * mins[a]);
    res = polresultant(quad, D, x);
    if (res != 0, return(["fails", Str("Res != 0 at try ", tr)])));
  \\ no certificate: look at the common roots
  g = quad; for (a = 1, #mins, g = gcd(g, mins[a]));
  ["NO CERTIFICATE", Str("deg gcd(quad, minors of the last try) = ", poldegree(g, x))];
};
forsubset_list(n, k) = { my(L = List()); forsubset([n, k], s, listput(L, Vec(s))); Vec(L); };
\\ testP on the left U: K/(t - Y2) in U for a root Y2 of K/t?  Certificate: Res(K/t, D) != 0.
testP(U, tries = 6) = {
  my(M = cols([U[1], U[2], PX]), mins, D, g);
  mins = [matdet(vecextract(M, S, [1..3])) | S <- forsubset_list(7, 3)];
  for (tr = 1, tries,
    D = sum(a = 1, #mins, (random(201) - 100) * mins[a]);
    if (polresultant(kt(x), D, x) != 0, return(["fails", Str("Res != 0 at try ", tr)])));
  g = kt(x); for (a = 1, #mins, g = gcd(g, mins[a]));
  [if (poldegree(g, x) > 0, "FITS", "NO CERTIFICATE"), Str("deg gcd(K/t, minors) = ", poldegree(g, x))];
};

\\ ---------------- candidate planes ([N5], Section 6)
mkmonic(G) = G / pollead(G);
\\ A' (b_11 = 0): K = (e0 + e1 t + e3 t^2) b + (e2 + e4 t) Jb + e5 J^2 b;  w = c_12 is a root of e0 + e1 w + e3 w^2
caseA() = {
  my(b = bvec, S = [b, Tm(b), Tm(Tm(b)), Jm(b), Tm(Jm(b)), Jm(Jm(b))], M = cols(S), e);
  if (matrank(M) != 6, error("A: b, tb, t^2b, Jb, tJb, J^2b dependent"));
  e = matinverseimage(M, KV~); if (#e == 0 || M*e != KV~, error("A: K not in their span"));
  if (e[3] == 0, error("A: e3 = 0"));
  print("A': K in <b, tb, t^2b, Jb, tJb, J^2b> (rank 6); e3 != 0, so w = infinity does not occur");
  mkmonic(e[1] + e[2]*pv + e[3]*pv^2);
};
\\ data [U', U, U7] of the A' plane with node w
planeA(w) = {
  my(Jb = Jm(bvec), wb = Tm(bvec) - w*bvec, U = [Jb, wb], L7 = [Jb, Tm(Jb), Jm(Jb), wb, Tm(wb), KV], U7, Up, ok);
  if (rk(U) != 2 || rk(L7) != 5, error("A: dimensions"));
  U7 = Vec(matimage(cols(L7))); U7 = vector(#U7, a, Vec(U7[a]));
  Up = annV6(U7); if (#Up != 2, error("A: dim U'"));
  ok = (rk(concat(U7, [Jm(wb)])) == 5);
  [Up, U, U7, Str("J(t-w)b in U7: ", ok)];
};
\\ U, U7 from U' (cases B1, B2): U = annihilator in V_6 of U'+tU'+JU', U7 = annihilator in V_7 of U'
planeB(Up) = {
  my(S = [Up[1], Up[2], Tm(Up[1]), Tm(Up[2]), Jm(Up[1]), Jm(Up[2])], r = rk(S), rK = rk(concat(S, [KV])), U, U7);
  U = annV6(S); U7 = annV7(Up);
  if (#U7 != 5 || rk(Up) != 2, error("B: dimensions"));
  if (#U != 2, return([Up, U, U7, Str("dim(U'+tU'+JU') = ", r, ", with K ", rK, ", dim U = ", #U)]));
  [Up, U, U7, Str("dim(U'+tU'+JU') = ", r, ", with K ", rK)];
};
\\ 6x6 minors (delete one row) of the 7x6 matrix of U'+tU'+JU' for U' = <w*, u>
minors7(u) = { my(M = cols([wst, u, Tm(wst), Tm(u), Jm(wst), Jm(u)])); vector(7, r, matdet(vecextract(M, setminus([1..7], [r]), [1..6]))); };
gcdlist(v) = { my(g = 0); for (a = 1, #v, g = gcd(g, v[a])); g; };
\\ B1 (b_11 != 0, a_{12,11} = 0, Jb in U): u2 = Sa + mu Sb, u2 orthogonal to Jb, tJb, J^2b
caseB1() = {
  my(Jb = Jm(bvec), A3 = annV6([Jb, Tm(Jb), Jm(Jb)]), Sa, Sb, G, ok = 0, ri);
  if (#A3 != 3 || rk(concat(A3, [wst])) != 3, error("B1: annihilator"));
  for (i = 1, 3, for (j = i+1, 3, if (!ok && rk([wst, A3[i], A3[j]]) == 3, Sa = A3[i]; Sb = A3[j]; ok = 1)));
  B1Sa = Sa; B1Sb = Sb;
  G = gcdlist(minors7(Sa + pv*Sb));
  ri = rk([wst, Sb, Tm(wst), Tm(Sb), Jm(wst), Jm(Sb)]);
  print("B1: annihilator of Jb, tJb, J^2b in V_6 has dim 3 and contains w*; at mu = infinity dim(U'+tU'+JU') = ", ri);
  if (ri <= 5, error("B1: mu = infinity is a candidate; not handled"));
  mkmonic(G);
};
\\ B2 (b_11 != 0, c_12 = c_11 = nu): u2 orthogonal to (t-nu)b, t(t-nu)b, J(t-nu)b, J^2b; normalized by B(u2, t) = 0
caseB2() = {
  my(nb = Tm(bvec) - pv*bvec, S5 = [nb, Tm(nb), Jm(nb), Jm(Jm(bvec)), Ek(1)], M5, u, cg, G, ninf, Ui);
  if (Bf(wst, Ek(1)) == 0, error("B2: B(w*, t) = 0"));
  for (a = 1, 4, if (Bf(wst, S5[a]) != 0, error("B2: w* not orthogonal")));
  M5 = matrix(5, 6, a, i, Bf(Ek(i), S5[a]));
  u = vector(6, i, (-1)^i * matdet(vecextract(M5, [1..5], setminus([1..6], [i]))));
  if (M5 * u~ != 0, error("B2: cofactor vector"));
  cg = gcdlist(u);
  print("B2: content of the cofactor vector has degree ", poldegree(cg, pv), " in nu; degrees of the entries ", vector(6, i, poldegree(u[i], pv)));
  if (poldegree(cg, pv) > 0, error("B2: content not constant: rank M(nu) < 4 somewhere; not handled"));
  B2u = concat(u, [0]);
  G = gcdlist(minors7(B2u));
  \\ nu = infinity: (t-nu)b -> b
  Ui = annV6([bvec, Tm(bvec), Jm(bvec), Jm(Jm(bvec))]);
  if (#Ui != 2, error("B2: dim at infinity"));
  ninf = rk([Ui[1], Ui[2], Tm(Ui[1]), Tm(Ui[2]), Jm(Ui[1]), Jm(Ui[2])]);
  print("B2: at nu = infinity U' has dim 2 and dim(U'+tU'+JU') = ", ninf);
  if (ninf <= 5, error("B2: nu = infinity is a candidate; not handled"));
  mkmonic(G);
};

\\ ---------------- fields and points
\\ irreducibility of g over L: the norm of g(pv - j th) to Q is squarefree and irreducible for some j
irredL(g) = {
  my(gl = liftall(g), N);
  if (poldegree(g, pv) == 1, return([1, 0]));
  for (j = 0, 5, N = polresultant(subst(gl, pv, pv - j*th), T24, th);
    if (issquarefree(N), return([polisirreducible(N), j])));
  error("irredL: no squarefree norm");
};
\\ the three tests at one component; plane(p) returns [U', U, U7, note]
testcomp(name, g, plane) = {
  my(d = poldegree(g, pv), p, irr, D, rA, rB, rP, rC);
  irr = irredL(g); if (irr[1] != 1, error("factor not irreducible over L"));
  g = g / pollead(g); p = if (d == 1, -polcoef(g, 0, pv), Mod(pv, g));
  D = plane(p);
  if (#D[2] != 2, print(name, ": degree ", d, " over L (", 24*d, " points): ", D[4], " -- U has the wrong dimension, no candidate"); return(0));
  rA = testA(D[1]); rB = testB(D[2], D[3]); rP = testP(D[2]); rC = testP(D[1]);
  print(name, ": degree ", d, " over L (", 24*d, " points; norm irreducible, shift ", irr[2], "); ", D[4],
        "; testA ", rA, "; testB ", rB, "; testP ", rP, "; control testP(U') ", rC);
  24*d;
};
runcase(name, G, plane) = {
  my(F = nffactor(T24, G), n = 0, tm, Pr);
  Pr = prod(a = 1, matsize(F)[1], F[a, 1]^F[a, 2]);
  if (G != pollead(G) / pollead(Pr) * Pr, error("factorization does not multiply back to G"));
  print(name, ": G has degree ", poldegree(G, pv), " over L; squarefree part degree ", poldegree(G / gcd(G, deriv(G, pv)), pv),
        "; factors over L: degrees ", vector(matsize(F)[1], a, poldegree(F[a, 1], pv)), " multiplicities ", F[, 2]~);
  for (a = 1, matsize(F)[1], tm = getabstime(); n += testcomp(Str(name, " factor ", a), F[a, 1], plane); print("   (", (getabstime() - tm) \ 1000, " s)"));
  print(name, ": ", n, " points in all");
  n;
};
\\ self-check of PX: at each root of K/t (over its stem field) P(Y2) is proportional to K/(t - Y2)
chkPX() = { my(r = Mod(th, kt(th)), v = substvec(PX, [x], [r]), w = polvec(vecpol(KV) / (t - r)));
  if (v != w, error("PX")); print("PX: P(Y2) = K/(t-Y2) at a root Y2 of K/t (checked in Q[Y2]/(K/t))"); };

\\ ---------------- controls
\\ testA: planted planes <Jv, (t-w)v> over Q (v in V_5 random, w != 0) and random planes of V_6
ctlA(n) = { my(fit = 0, rej = 0, v, w, Up);
  for (i = 1, n, v = concat(vector(5, j, random(41) - 20), [0, 0]); if (v[1] == 0, v[1] = 1);
    w = (random(40) + 1) / (random(9) + 1) * (-1)^i; Up = [Jm(v), Tm(v) - w*v];
    if (testA(Up)[1] == "FITS", fit++));
  for (i = 1, n, Up = vector(2, a, concat(vector(6, j, random(41) - 20), [0]));
    if (testA(Up)[1] == "fails", rej++));
  print("control testA: ", fit, " of ", n, " planted planes <Jv,(t-w)v> fit; ", rej, " of ", n, " random planes fail"); };
\\ testP: planted planes <K/(t-Y2), r> over Q(Y2) = Q[th]/(K/t), and random planes over Q
ctlP(n) = { my(fit = 0, rej = 0, r2 = Mod(th, kt(th)), kd = polvec(vecpol(KV) / (t - r2)), Up);
  for (i = 1, n, Up = [kd, concat(vector(6, j, random(41) - 20), [0])]; if (testP(Up)[1] == "FITS", fit++));
  for (i = 1, n, Up = vector(2, a, concat(vector(6, j, random(41) - 20), [0])); if (testP(Up)[1] == "fails", rej++));
  print("control testP: ", fit, " of ", n, " planted planes fit; ", rej, " of ", n, " random planes fail"); };
\\ testB on a genuine right half of type B over F_q: Uh = its U_6(12), U7h = its U_7(12) (right variable)
\\ left data: U = annihilator in V_6 of U7h, U7 = annihilator in V_7 of Uh
ctlBone(q, Uh, U7h) = { my(f = v -> concat(Mod(v, q), vector(7 - #v)), Ur = apply(f, Uh), U7r = apply(f, U7h), U, U7);
  U = annV6(U7r); U7 = annV7(Ur);
  if (#U != 2 || #U7 != 5, return(["BAD DIMENSIONS", #U, #U7]));
  testB(U, U7); };
\\ genuine type-A half over F_q at the right end: testA on its U_6(12) (expected FITS), testB on the left data (no expectation)
ctlAone(q, Uh, U7h) = { my(f = v -> concat(Mod(v, q), vector(7 - #v)), Ur = apply(f, Uh), U7r = apply(f, U7h), U, U7);
  U = annV6(U7r); U7 = annV7(Ur);
  if (#U != 2 || #U7 != 5, return([["BAD DIMENSIONS"], [#U, #U7]]));
  [testA(Ur), testB(U, U7)]; };

\\ ---------------- the same tests in the absolute field F = Q[th]/(T_abs) of a component (faster for large degree)
\\ G: parameter polynomial over L; idx: index of the factor; u2of(F-parameter, map) returns the second vector of U' in F
runabs(name, G, idx, u2of) = {
  my(F = nffactor(T24, G), g, d, R, Tab, A, kk, mp, par, Up, D, rA, rB, rP, rC, irr);
  g = F[idx, 1]; g = g / pollead(g); d = poldegree(g, pv);
  irr = irredL(g); if (irr[1] != 1, error("factor not irreducible over L"));
  R = rnfequation(T24, g, 1); Tab = subst(R[1], pv, th); A = subst(lift(R[2]), pv, th); kk = R[3];
  mp = (e -> Mod(subst(lift(e), th, A), Tab));                  \\ L -> F
  par = Mod(th, Tab) - kk * Mod(A, Tab);                          \\ the root of g in F
  if (subst(subst(liftall(g), th, A), pv, par) != 0, error("runabs: root"));
  Up = [apply(mp, wst), u2of(par, mp)];
  D = planeB(Up);
  rA = testA(D[1]); rB = testB(D[2], D[3]); rP = testP(D[2]); rC = testP(D[1]);
  print(name, " factor ", idx, " (absolute field of degree ", poldegree(Tab), "): degree ", d, " over L (", 24*d, " points; norm irreducible, shift ", irr[2], "); ", D[4],
        "; testA ", rA, "; testB ", rB, "; testP ", rP, "; control testP(U') ", rC);
};
\\ image in F of a vector whose entries are polynomials in pv over L, at pv = n
mapu(u, n, mp) = vector(7, i, my(e = u[i]); if (e == 0, 0, sum(j = 0, poldegree(e, pv), mp(polcoef(e, j, pv)) * n^j)));
