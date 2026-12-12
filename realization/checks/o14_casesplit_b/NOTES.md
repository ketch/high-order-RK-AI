# Notes of check B of the order-14 / 24-stage case split (README of `cgpt/order14-24/`)

Date: 2026-12-12. The verdict and the item table are in `CHECK.md`; this file gives the method, the hand derivations
that are too long for the table, reproduction, and what is open. Labels as in `CHECK.md`.

## 1. Method

- All programs are my own (sympy, mpmath, and msolve for Groebner bases modulo a prime). Nothing in `cgpt/` was run,
  imported or edited. The README formulas were re-derived where the programs use them (the dependent shapes in
  Section 6, the recurrence of Section 7, the shape identity of Section 8 are solved from the defining relations, not
  copied).
- Proof standard for modular computations: (i) full column rank of an integer Macaulay matrix modulo p implies full
  rank over Q (Section 4, states I-alpha, I-beta, II-alpha; read off from the absence of standard monomials in the
  target degree for a reduced grevlex basis of a homogeneous ideal modulo p); (ii) emptiness of every affine chart of
  a multiprojective system with integral coefficients modulo p excludes zeros over every field of characteristic 0,
  because a zero over a number field reduces at a prime above p to a zero of the reduced system (Section 4, II-beta;
  the ten orbits of Section 6, at a degree-one place of the orbit's field). Chart emptiness = reduced Groebner basis
  [1] in msolve (laptop build HEAD-f5216f9, coefficients reduced below 2^31, input written without parentheses).
- Controls: every negative result has a matching positive control in the same code (relaxed systems with the t^7
  coefficient of (2) dropped; the end that is not excluded in each Section 6 orbit, which passes several opening
  tests; the zeros (b,c) of the six middle moments in Section 8; the cut formulas on genuine tableaux).
- The workstation was unreachable during this check (ssh timeouts from the start of the computations on), so every
  computation ran on the laptop, one core, each run between 1 s and about 90 s and under 100 MB resident (measured for the two
  largest: `s4_iib_charts.py` 97 MB, `s6_openings.py` 75 MB).

## 2. Results

1. [X] Section 1 constants, Section 2 formula (1), Section 3 state identities: `logs/s1_basic.log` (all pass).
2. [N] Cut formulas. For the 19-stage order-12 tableau `search/solutions/s19_p12_realization_first.txt` (within 1e-109
   of an exact method; 120-digit arithmetic, rank threshold 1e-50): d_k = 0,1,2,3,5,7 at both ends, n = dim E_6 + d'_5,
   and dim T_6(s) = 14 - s + #{Piv F'_5 > 19 - s}, dim T_5(s) = 11 - s + #{Piv F'_6 > 19 - s} at all 18 cuts, both ends.
   For two 25-stage order-14 tableaux (`..._first`, `..._small`): left (d_5,d_6,d_7) = (5,8,10), right (5,7,9), both
   cut formulas (with dim E_7 = 18 or 17) at all 24 cuts, both ends; right end T_5 profile 2,1,1,0 (type A).
   The right end is computed from the rows b w(A,C) read backwards (reflected tableau A' = P A^T P, C' = I - P C P,
   start column P b), which needs no division by b_i (one stored tableau has a zero weight).
3. [X] Section 4 by a second route (`s4_msolve.py`, `s4_iib_charts.py`): modulo 1000003, no standard monomial in
   degree 5 (I-alpha), 9 (I-beta, II-alpha); II-beta empty on all ten charts f_i = 1 x {v = 1, (u,v) = (1,0)}.
   Controls: relaxed systems have 30, 120, 120 standard monomials in degrees 5/9 and still at degree 20 (zeros exist),
   II-beta relaxed charts v = 1 nonempty.
4. [X] Section 6, dependent A2 (`s6_a2dep.py`): identical table; factors per (m,n): (1,3): 2w - 1 and a quartic;
   (1,4): degree 10; (1,5): (w - 1)^3 and degree 12, where w - 1 fails the coupling row; (2,4), (3,5): degree 5;
   (2,5): degree 10; zero node r = -165 (1,4), (1,5), r = -110 (2,5); "all" for (1,2), (2,3), (3,4), (4,5), where the
   coupling row is in the row space of the eight tests (generic r; the README's hand argument covers every r != 0).
5. [X] Section 6 openings (`s6_openings.py`, logs `s6_openings_part1.log`, `_part2.log`): primes 3011 (seven
   orbits), 3023 ((2,5)), 3001 (zero node); roots 1506 (= 1/2), 700, 628, 16, 1692, 1957, 1594, 0, 0, 0. The right
   end fails all eight tests for all ten orbits; at (1,5) the left end fails all eight as well (README: left).
6. [X] Section 7 (`s7_q2.py`): see `CHECK.md` items 17-18.
7. [X] Section 8, {0,1} (`s8_01.py`): T in the ideal of the six moments over Q[b,c] for the valuation pairs (1,1),
   (1,2), (2,2); Groebner bases with 3, 3, 2 elements.

## 3. Hand check of Section 9 (B-B boundary), main points

- Ordering of S = 13..15 (input of the chain at 13, simple node at 14, output at 15) is a basis change inside the block
  allowed by Section 5; then a_{14,13} = a_{15,14} = 0 and a_{15,13} != 0 (normalized edge), c_15 = y.
- U = T_6(12) has dimension 2 (14 - 12, no correction). K, W, CW, AW lie in T_7(12) (dimension 5); at stages 13, 14
  only W and CW are nonzero (AW_13 = 0, AW_14 = a_{14,13} = 0, K = e_24 there is 0), so relations are determined by
  their CW coefficients and there are exactly two: (C - D)W = M AW + vK. ZW lies in F_8, vanishes through 15
  (Z|_S = 0 and W starts at 13), and is killed by the rows of E^_5, whose restriction to the last nine stages has rank
  11 - 2 = 9; so ZW = 0, which gives (C - D)AW = (I + M)A^2W using AK = 0.
- M_11 = 0: first identity, first component, at stage 15: (c_15 - y)(W_y)_15 = M_11 a_{15,13}, with c_15 = y.
- If (y - c_16) a_{16,15} = 0 then ZAW (in F_9) vanishes through 16 and is killed by E^_4, whose last eight columns
  have rank 8 (dim E'_4 = 8, T'_4(8) = 0 for a non-gamma opening): ZAW = 0. At the first stage j with A^2W_j != 0
  (exists: J^2 f != 0 pairs nontrivially with P_5, Gram matrix of weight t^3 nonsingular [X]) one gets a coordinate d
  with M_dd = 0 and then (A^2 W_j)_d = 0, a contradiction. Correct.
- M_21 != 0 by the same argument applied to W_z (AW_z vanishes through 15, so ZAW_z = 0 globally); at stage 16,
  A^2W = (r, 0) with r = a_{16,15} a_{15,13} != 0, so (c_16 - y)(AW_y)_16 = r and (c_16 - z)(AW_z)_16 = M_21 r are
  nonzero. Correct.
- The stage-nine row is B(Jf, .) with f the polynomial of W_z: AW_z is in T_7(15) and nonzero at 16, so it is not
  the end column; discarding the endpoint gives the generator of R'_6(9). The map f -> B(Jf, .) on V_6 has matrix
  i!j!/(i+j+2)!, invertible [X].
- u = M_21 f_y = (t - z)f' + s f + z f'(0) K' (differentiate the second component; v_z = -z f'(0) from the linear
  coefficient, K_1 = 1), and (t - y)u + y u'(0) K = M_21 M_12 Jf. Correct.
- Nine mutual equations suffice: J D_z f = (t - z)f - Jf + z f'(0) K [X], B(Ja, d) = B(a, Jd) for a(0) = d(0) = 0,
  B(a, td) = B(a,d) - B(ta,d), and K kills V_6.
- B(D_z f, g) = F - zH and B(f, D_w g) = E - F - wH (with B(f,g) = 0, B(tf, g') = F, B(f,g') = E), hence
  (1 - z - w) H = -h; the same computation for node eigenvectors gives the four-entry formula. Disjoint spectra
  (Section 5) give 1 - lambda - mu != 0 (lambda left node, mu right node in reflected time).
- Endpoint derivatives: U = Ann_{V_6}(U' + JU') (four functionals independent modulo the kernel K); a'(0) = 0 for a
  node eigenvector forces a' in U, then t a' in U, then a monomial, so U contains t^{m-1}, t^m; the stage identities
  Cx = v and Cv = (m+1)Av (F_7 exhausted at 10) contradict at the first nonzero entry of v. Correct.
- Reconstruction: in node bases H = diag(a'(0)) [-kappa/(1 - lambda_i - mu_j)] diag(d'(0)), Cauchy determinant
  nonzero for distinct nodes [X]; T = diag(lambda) H from B(D_lambda a, d) = 0; L = T H^{-1}. The trace test: on the
  node eigenbasis (simple, double) T' = S' + I is upper triangular with zero double diagonal entry, so
  tr(L'T') = mu_simple tr(T') and the displayed determinant vanishes. Correct.

## 4. Reproduce

From this folder, on a machine with Python 3, sympy 1.14, mpmath and msolve (set `MSOLVE` if not on the path):

    python3 s1_basic.py                       # Sections 1-3, 9 constants (2 s)
    python3 s1_cuts.py ../../../search/solutions/s19_p12_realization_first.txt 12   # (1 s)
    python3 s1_cuts.py ../../../search/solutions/s25_p14_realization_first.txt 14   # (6 s)
    python3 s4_msolve.py Ia; python3 s4_msolve.py Ia relaxed   # also Ib, IIa (each < 10 s)
    python3 s4_iib_charts.py 0 10; RELAX=1 python3 s4_iib_charts.py 0 10              # (about 60 s each)
    python3 s6_a2dep.py                       # (18 s)
    ORBITS=0,1,2,3,4 python3 s6_openings.py; ORBITS=5,6,7,8,9 python3 s6_openings.py  # (about 60-90 s each)
    python3 s7_q2.py                          # (10 s)
    python3 s8_01.py                          # (28 s)

`s4_mixed.py` builds the generators of Section 4 (imported by the two Section 4 scripts; run alone it also writes
Singular scripts `sing_*.sing` for an exact std over Q; these were not run, because the workstation was unreachable, and are not kept)
and checks the II-beta generators on the physical parametrization. `lib.py` holds the pairing, J and K.

## 5. Open (for the supervisor)

- The three I-alpha B-B pairs (I-alpha with I-alpha, I-beta, II-alpha) rest only on `order14_proof7` Sections 1 and
  2b, [C0-p], not checked by a second person. Not checked here.
- A2: the reduction of independent-column ends to ordinary II-beta F2 (`interior/end_checks/README.md`) is unchecked.
- Branch 1: README Section 8 apart from {0,1} and the remaining component is unchecked.
- Optional: run the Singular scripts `sing_*.sing` (std over Q) as a third, exact route for Section 4.
