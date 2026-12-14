# Referee review of writeup/order14/ (2026-12-14)

Scope: order14.tex, macros.tex, sections/*.tex, order14.bib, read in full. Line numbers refer to the sections after
the edits of EDITS.md (the edits did not shift any line). Severity: **error** (a false statement or number),
**gap** (a step or status claim that is not justified as written), **unclear**, **minor**.

## Summary

I found no error that breaks the proof. Every leaf of the case list (sec2:732-770, Figure 1) is excluded somewhere,
with hypotheses that match: d_4 = 4 (lem:set-d4), gamma (P4, Gb; sec:gamma), A-B (thm:ab), A-A with the monomial
subcase (sec2:747-751), A1 with nodes {0,1} (lem:01), one endpoint node (sec:aa-endpoint), no endpoint node
(prop:aac-a1), A2 dependent (prop:dep), A2 independent (prop:aac-a2), the nine B-B pairs (thm:bb-nine) and
IIb-IIb (thm:iib). No proof uses a statement that holds only modulo a prime without Hensel lifting, a
degree-preserving reduction used as an upper bound, a nonzero integer minor, or a properness argument.

The findings are: four wrong numbers or statements (findings 1-4), status claims that do not meet the note's own
definition of "checked twice" (finding 5), six small gaps in hand arguments (6-11), notation clashes (12-22), and
minor points (23-30). Finding 0 lists the sentences to update for FINDINGS 257.

## 0. Sentences to update for the A2 endpoint orders (FINDINGS 257; not edited, as instructed)

- sec5_aa_curves.tex:936-941: "The computation was redone with independent exact code, which found the same 19
  factors and the same bounds (\findings{215}; o14_round4_a), and the 19 rows were confirmed numerically by
  following the 40 sheets to |lambda_0| = 10^{-10} (o14_round4_b)." Add the second exact check
  `realization/checks/o14_a2_endorders_b` (\findings{257}): its own plane model, Newton-Puiseux expansion and cut
  orders; 19 branches over 40 sheets at lambda_0 = 0, all 57 orders exact, giving 240 and 833; at lambda_0 = 1
  computed directly (833 regular, 0 mixed), so the reflection step (sec5:935-936) is confirmed independently.
  F257 also notes that four I_L lower bounds of o14_round4_a (rows 1, 11, 15, 18) are below the exact values and do
  not enter the totals; worth one clause if the note keeps citing round4_a's bounds.
- sec5_aa_curves.tex:907-908 ("Puiseux expansions of X at lambda_0 = 0"): could add "and, in the second check,
  also at lambda_0 = 1".
- sec8_verification.tex:63-66: remove the TODO comment; add \findings{257} to "(\findings{253}--\findings{256})".
- appA_cases.tex:55: add 257 to the FINDINGS column of "A2, independent central columns" (the folder
  o14_a2_endorders_b is already listed at line 54).
- appA_cases.tex:86-87: the TODO is now stale in both parts: o14_simpl_branch2_a/b are recorded (F256, already
  in the Branch-2 row), and o14_a2_endorders_b is F257.

## Errors

1. **sec8_verification.tex:20-27, error.** Kind (ii) says that a dimension computed modulo p "bounds ... the
   dimension of a quotient ring from above". This is false in general for affine quotients: Q[x]/(px-1) has
   dimension 1 over Q, while F_p[x]/(px-1) = 0. The note's only use (thm:branch1cert, sec4:635-650) is correct
   because it proves properness over Z_(p) and accounts for the multiplicity at zeta = infinity; FINDINGS 178
   records the valid homogeneous version and lists the affine degree modulo p as not valid. The proof is not
   affected. *Fix:* restrict the sentence to Hilbert functions of homogeneous ideals, or to schemes shown finite
   over Z_(p), and point to thm:branch1cert.

2. **sec8_verification.tex:61, error (number).** "The 60 check folders are listed in app:cases." The table of
   appA_cases.tex lists 57 distinct folders (all exist). The note cites four or five further check folders elsewhere
   (order12, order16_lower_a, order16_end, order14_lower_closed, o14_quoted_inputs), which do not make 60 either.
   *Fix:* "57", or list the missing folders and count again.

3. **sec6_bb.tex:771-772, error (number).** "parametrized by the roots of polynomials over L of degrees 2, 3 and 8
   (squarefree parts), giving 48+72+144 = 264 points." With [L:Q] = 24, degree 8 would give 192 points. The B2
   polynomial has degree 8 = g h^2 with squarefree part of degree 6 (realization/one_more/order14_gamma_p4/NOTES.md:106,
   o14_gamma_p4_b CHECK.md item 6), and 24*6 = 144. *Fix:* "degrees 2, 3 and 6 (squarefree parts; the third is the
   squarefree part of a polynomial of degree 8)".

4. **sec6_bb.tex:472 (with 447-449), error (order of a bidegree).** "An exact equation C_IIb of bidegree
   (324,420)" for C_IIb(kappa, chi). In the note's convention (Gamma(kappa,chi) of bidegree (48,29), sec5:197-198)
   this reads deg_kappa = 324, deg_chi = 420, but the curve has degree 420 in kappa and 324 in chi:
   cgpt_o14_round8_a CHECK.md 2.1 gives k-degree 1068-648 = 420 and X-degree 954-630 = 324, and it tracks "all
   324 roots X of C(k,X)" for fixed k. The lemma's own statement (kappa has degree 324 and chi degree 420 on S,
   sec6:448-449; also sec7:109-110) is consistent with the correct order. *Fix:* "of degree 420 in kappa and 324
   in chi".

## Status claims

5. **sec8_verification.tex:51-56 and 63, gap (status).** The note defines "checked twice" strictly: two agents
   each re-derived or recomputed with their own programs; "Rerunning ChatGPT's programs, and confirming a statement
   modulo a prime, do not count as checks of an exact statement." It then states "Every case of sec:cases was
   checked twice". Under this definition, these steps have one independent exact computation only (the same
   situation as the A2 endpoint orders before F257):
   - (a) lem:v2f4 (sec4:534-562): one exact check, o14_section8_v2f4_exact (F243, "rerun by the supervisor");
     the other check, o14_section8_b Section 4, found the eliminant modulo three primes only (F243).
   - (b) the m = 1 F2 rows of tab:shapes, P_21, and the exclusion of the 43 finite-shape orbits
     (prop:endpointcases, prop:finiteshapes; sec4:419-523, 564-588): recomputed with own code only by
     o14_section8_b. o14_casesplit_a item 8.9c is marked "R" (rerun, logic reviewed, "the elimination code itself
     not rewritten"); o14_casesplit_b checked Section 8 only for the pair {0,1} (its CHECK.md lines 42-44, 123).
     sec4:525-530 describes this honestly; sec8 does not.
   - (c) lem:aac-charges (sec5:950-971): exact with own code in o14_a2_quartic_b2 (F233); o14_round4_a reran
     ChatGPT's scripts ([R], its CHECK.md line 66). sec5:960-963 says so.
   - (d) lem:iib-special (sec7:70-130): cgpt_o14_round10_a reran ChatGPT's targets and computed some
     multiplicities modulo primes; the exact own computations are cgpt_o14_round10_b (64 of 78 records) and F246
     for the rest, so each group has one independent exact computation.
   FINDINGS 240, 243 and 246 count these as checked twice under a looser convention (two checks, at least one
   exact, a reread with rerun counting for the logic). *Fix:* state the convention actually used in sec8:51-56, or
   list these steps as having one independent exact computation (as the note did for the A2 endpoint orders),
   or obtain second independent checks for (a) and (b).

## Gaps in hand arguments

6. **sec3_ab.tex:164-175, gap.** The stage-seven functional is used "on V_5" (and eq. stage9 for all p in V_5),
   but lem:set-opening(a) (sec2:445-452) gives N_7 only on V_4. N_7 is defined on V_5 (r_7 lies in R_5(7)), and
   the formulas extend: from r_7(C-c_7) in R_4(6) one gets N_7(t^5) = 5 in opening I and kappa^5 - Upsilon(kappa)
   in opening II (I checked both with SymPy). *Fix:* state lem:set-opening(a) on V_5, or add this one-line
   extension.

7. **sec4_aa_ranks.tex:133-135, gap.** "Recall from sec:set-first, sec:ab that its opening gives the opening
   quintic h in U_5(9), namely h = Jq in state alpha and h = (t-X)q in state beta." Neither section states this
   (only for gamma ends, lem:set-gamma(a)). It follows in one line: (r_9 A)_8 = (r_9)_9 a_{9,8} = delta_8 (r_8)_8,
   so a_{9,8} = 0 in state alpha and Ax_q lies in T_5(9); in state beta c_8 = c_9 and (C - c_9)x_q lies in T_5(9).
   *Fix:* add it to lem:set-opening(c).

8. **sec4_aa_ranks.tex:564-573, gap.** The Galois-orbit description is made only for factors H of
   Res_beta(a, P_m) "that [have] multiplicity one (or with a linear)", and prop:finiteshapes then concludes that
   beta is not a root of any polynomial of tab:shapes. The note never says that every such H has multiplicity one
   (or a is linear); o14_section8_b verified this exactly (CHECK.md lines 136-138). *Fix:* state it, with the
   source.

9. **sec4_aa_ranks.tex:499-506, unclear (small gap).** In the m = 2 analysis, the case Ia, F4, with U_5(9) not in
   t^2 P is not addressed explicitly. It is impossible: U_5(9) meets t^2 P in the line of h, which has valuation 3,
   while f-bar in U_5(9) has valuation 2. *Fix:* one sentence.

10. **sec6_bb.tex:55-57, minor gap.** The change of basis that orders stages 13-15 as input, simple, output cites
    lem:invline, whose statement is that such a change can change the type of an end. Here one needs that it does
    not: the new T'_5(11) corresponds to span{z'^*_1} intersected with W', which is zero by prop:bbblocks(c), and
    stages 1-12 are unchanged. *Fix:* cite the proof of lem:invline and add this sentence.

11. **sec3_ab.tex:342-345, unclear.** The second check's IIb route ("the unit ideal on all ten affine charts of
    P^4 x P^1" modulo 1,000,003) proves the claim only through the projective reduction argument (an empty
    bihomogeneous variety over the algebraic closure of F_p gives a Macaulay matrix of full rank modulo p in some
    bidegree, hence over Q). For affine systems a unit ideal modulo p says nothing over Q (e.g. 1 + px). The check
    record states the projective argument (o14_casesplit_b CHECK.md item 6); the note should too.

## Notation

12. **gamma, two global meanings (unclear).** Density gamma(tau_w) (sec2:34, 43; notation.tex:38) and the state
    gamma (sec2:16, 461 and later; notation.tex:57). *Fix:* rename the density, e.g. write the conditions as
    bw eta = 1/tau_w! or use rho(tau).

13. **p, several meanings within sections (unclear).** p = 14 (global), a prime (sec3:294, sec4:268-269,
    sec5:582, sec6:719, notation.tex:27), and a polynomial (sec3:107, 165-175; sec4:137, 153, 234-238, 246, 453,
    472-474; sec5:33 "p_1, p_2"); also pole orders p_1, p_2 (sec6:629) and polynomials p_0, p_1, p_2 next to the
    prime p = 1,000,039 (sec6:791-793). notation.tex:27 claims p is a prime outside sec:setting. *Fix:* choose an
    unused letter for polynomials in sec3-sec5 and for the Gb polynomials.

14. **xi, two meanings (unclear).** Global opening node/scale (notation.tex:51); sec5:40-41 also uses xi as the
    variable of Phi. *Fix:* a separate variable for Phi.

15. **alpha, beta (unclear).** States alpha, beta and: the shape parameter beta and alpha_0 (sec4:371-380), with
    "(beta)" for the state in the same paragraph (sec4:501); beta_d, beta_s (sec6:82), scalars alpha, beta
    (sec6:283), traces beta_0, beta_1 (sec6:553); sequences alpha_j, beta_j (sec7:20-22) in a section about
    state beta.

16. **Prime in sec6 (unclear).** sec6:29-30 says a tilde, not a prime, marks reflected objects "since primes denote
    derivatives here", but sec6:44-48 and 209 write F'_6, R'_6(9), E'_5, T'_5(9), E'_4, T'_4(8), T'_6(12).
    *Fix:* "For the polynomial objects introduced in this section ...", in line with notation.tex:8-11.

17. **f, g, x declared global (unclear).** notation.tex:64-65 lists x, f (tail and quintic) and y, g as global, but
    sec2 uses x, f, g generically (e.g. sec2:175, 260, 701), and sec6 redefines f (polynomial of x_s, sec6:145),
    g (elements of U-tilde) and x (sec6:249). *Fix:* mark them in the table as symbols of sec3-sec5.

18. **sec6 letters with two meanings (minor).** L (node operator, global per notation.tex:75) and the factors
    L_3, L_11, L_22, L_25 (sec6:462); R(Omega_2) (sec6:459), R_d (sec6:683), R(kappa) (sec6:793) and the global
    R_k(m); sigma (sec6:146) and sigma_1, sigma_2 (sec6:787), which are varsigma_1 + varsigma_2 and
    varsigma_1 varsigma_2 in the notation of lem:set-gamma(b); P as a place (sec6:539) and P_6, P_7.

19. **sec4 letters with two meanings (minor).** H (sec4:410) and H(lambda) (sec4:566); a in Z[s] (sec4:267),
    a(beta) (sec4:565), the index a in (a,d) (sec4:60) and a_ij; u_0, u_1, u_2 (sec4:98) and u_beta, u_xi
    (sec4:637); v (sec4:244) and v_0, ..., v_3 (sec4:107); T (sec4:395) and T_k(s); Q_4 (sec4:492) and Q_2(f);
    c in Q (sec4:491) and the nodes c_i; s (sec4:200) and T_k(s); varsigma (sec4:199) and the global
    varsigma_1, varsigma_2.

20. **sec2:25 and 458, minor.** delta_j is declared local to a proof, but delta_7, delta_8 occur in the statement
    of lem:set-opening(c).

21. **sec6:649, minor.** "9p_0" is undefined (FINDINGS 242: 9 p_0 = 23,814). *Fix:* give the number.

22. **Reflection convention, unclear.** sec2:765-769 and the Figure 1 caption (sec2:833-834) put the earlier state
    on the left; sec6:21-24 puts it on the right (the "source"). *Fix:* use one convention.

## Minor points

23. **sec5:952-953, unclear.** "the dependent shape of valuation one and degree three of lem:depshapes":
    lem:depshapes treats only deg f = 5 (sec4:303; sec4:351-352 says lem:flags makes the lower degrees
    unnecessary). *Fix:* describe the shape here or cite ChatGPT's Section 6 / F233.

24. **sec7:84 and 125, unclear.** The table counts "34 branch computations" (Newton groups); the proof says
    "64 of the 78 Newton groups". The 78 are Newton branch records (cgpt_o14_round10_a CHECK.md line 33).
    *Fix:* "64 of the 78 Newton branch records".

25. **sec8:39, 93, 98 and appA:44, 48, unclear.** "Branch 1" and "branch 2" are never defined in sec4/sec5.
    *Fix:* define them once in sec:cases or write "A1 with one endpoint node" / "A1 with no endpoint node". The
    appendix rows "A1 with a central endpoint" and "Branch 1 (A1, one endpoint)" also overlap.

26. **sec3:128, minor.** "(C - rho_1)Ax in T_7(15) = span{K, J^2 f}" mixes columns and polynomials; write
    U_7(15).

27. **sec7:116, minor.** "the row-2 scale polynomial" is not defined (it is P_6 after clearing the row-2 coefficient
    2 Omega_2 Omega_1 of nu_0).

28. **sec3:360-361 (tab:controls), minor.** The sign of the "residual" is not stated. I recomputed all four rows:
    the relations hold through degree 6 and K - (Gamma f + w J^2 f) has t^7 coefficient minus the listed residual
    (e.g. 31 = -10 mod 41 for Ia). *Fix:* define the residual as the t^7 coefficient of Gamma f + w J^2 f - K.

29. **sec6:390, minor.** The Ia moments are cited to "F230, check B"; F242 (Q13) re-derived them in both checks,
    which is the better citation.

30. **Style, minor.** lem:aac-w (sec5:156-168) repeats lem:fourcols(b) (sec4:104), and lem:A1A2 (sec4:37-49)
    repeats item (2) of sec:cases (sec2:743-751); STYLE.md asks to say a thing once. American spelling: "fibre" and
    "centre" corrected (EDITS.md). Every display is introduced by a sentence (checked mechanically for all
    `\[`, equation, align and gather environments).

## What I verified

- SymPy, exact: K is orthogonal to V_6, K(1) = K'(0) = 1, <K> = 1/56; the pairing rules (eq:set-pair-rules,
  eq:bb-ibp); N_5, N_6, N_7 vanish on both opening quartics; the opening-I relation t(t-1)q = (6t-3)Jq - 6J^2q;
  the determinant 0 (opening I) and -kappa^2(18kappa^3-39kappa^2+25kappa-3)/691200 (opening II); the rank-five
  locus of lem:set-gamma (c(c-1) in opening I; kappa on the cubic in opening II); the P4 equations (a Groebner
  basis of the N_9 conditions gives the quartic and 70kappa = ..., equal to both stated forms modulo the quartic);
  the quartic is irreducible; Jq_D = t^2(t-1)^2(2t-1)/2.
- sec3: the moment formula (eq:nu); both rows of tab:stateids vanish on the Ib and IIa parametrizations;
  4nu_6 - (9xi+6zeta)nu_5 + ... = 120 N_9(J^2 q); 60 J^2 q = 2t^6 - 6t^5 + 5t^4; the Macaulay sizes 210, 2982,
  20,020 and the IIb row count 3030 (from the generator bidegrees and the quotient dimensions); all four positive
  controls of tab:controls (modulo 41, 29, 31, 19, including the Ia Hankel minors).
- sec4: the phi_1 = 0 case (gcd nu^2); det = -(s+1)/5760; the five shapes for j = 7..11, their A1 and A2
  kernels; the dependent-shape recurrence; the gcds (lambda_0-1)^3 Phi_12, Phi_10, Phi_5, 1 and that 500, 287, 577
  are roots modulo 1009; rho = -165, -110 and the rank-four case m = 4; the endpoint recurrence, alpha_0, delta_0
  and both formulas for f-bar_5; the coefficient formula in lem:fourcols(b).
- sec5: the first row of the inverse Gram matrix; theta_4 is irreducible and symmetric; the divisibility orders
  in lem:aac-div; the Newton-polygon computation of lem:aac-local; every sum in tab:aac-bases and tab:aac-count;
  790 - 588 - 79 = 123; the degree bounds 11,885, 20,010, 910; the S-degrees 129 = 69 + 4*15 and the resultant
  identity degrees (201 on both sides).
- sec6: the four-entry identity, eq:bb-rows (rows 2-6) and eq:bb-row1 (up to the factor xi), theta_j, the
  Sigma_2 row 1 coefficients, J D_omega f, the Ia row polynomial P(j) and its special cases; every entry of
  tab:bb-identity; the degrees of the G headers (439, 2409, 2341).
- sec7: the column sums of tab:iib-special, 14,757 = 108 + 3*4883 = 13,829 + 691 + 237, and the regrouping
  13,829 + 467 + 64 + 397.
- Numbers against FINDINGS 208-257 and the check records: all numbers in sec3-sec7 that I compared agree
  (e.g. 96 elements and 510 monomials, 5418 and 254935937, 7396, 43 orbits with 1129 / 242 / 420, e from 43
  primes, the places of tab:bb-places, 1336 fibers, 51/7/7 relations, the forced orders of H_IIb and the 612-degree
  factor, 1641, R of degree 66 with root 794614 and residue 228351, 1,728 with its factor degrees and the primes
  65537, 786433, 167772161, 66 expanded branches), except findings 2-4.
- Every \findings{n} citation matches what item n says, apart from the status points of finding 5.

## Compile

`drafting/review/build/`: pdflatex, bibtex, pdflatex twice. 63 pages; no errors, no undefined references or
citations, no LaTeX or BibTeX warnings. Box warnings: 4 overfull (1.03 pt, the longtable of appA_cases.tex) and
24 underfull (16 in the appA table and 2 in the notation table, where long \repo paths sit in narrow columns; 6 in
running text of sec3-sec6, badness 2285-3049).
