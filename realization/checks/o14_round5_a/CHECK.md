# Check A of ChatGPT's round five on order 14 with 24 stages: the I-alpha / II-beta exclusion

Date: 2026-12-11. One independent checker (AI agent, "checker A"); not peer reviewed, not formalized.
Scope: the certificate and its logic for the headline claim of `cgpt/order14-24/round5.md`, Sections "A polynomial
certificate for the complete I-alpha source", "The small and multiple fibres", "Coordinates on the degree-422 orbit"
and "Tests on both reflected eigenlines": **the B–B pair I-alpha / II-beta is excluded over every field of
characteristic 0** [P, X]. The other round-five material (I-beta and II-alpha residue checks, the ordinary II-beta
sections k = 2X+4, 2X+5, the workstation drivers) is not checked here.
Version checked: copy in `src/` taken 2026-12-11 22:18 (+03); SHA-256 of every file in `src_manifest.sha256`.
Nothing in `cgpt/` was edited. **None of ChatGPT's programs was run or reused**: all code in `code/` is mine
(Julia 1.10 + Nemo 0.51 on the workstation, cores 60 and 61), written from the definitions in README.md
Sections 1, 3, 9 and bb/README.md ("Moments of the scalar identity", "I-alpha"). Only ChatGPT's data files are
used as the objects under test: the curve of `bb/ia.json` (after checking it against my own derivation),
the integer certificate `bb/round5/ia-inverse.txt.gz` (H and U), and `bb/round5/ia-eliminant.txt` (F).

Labels: [P] re-derived by hand; [X] own exact computation over Q or a number field; [M] modulo a prime;
[Q] quoted, not checked here (location given).

## 1. Verdict

| Claim (round5.md) | Verdict |
|---|---|
| (1) Identity tau U = H C_T in Q(C), verified on 1,196 rational fibres, made global by the pole bound 20,898 | **Correct** [X, P]. My own C, scale and tau (no ChatGPT code) satisfy the identity exactly with ChatGPT's H and U on **1,336 fibres (24,048 distinct zeros > 20,898)**, with no failure: indices 0..1299 of ChatGPT's enumeration (1,296 accepted; rejected only 1/2, 3, 5/3, 11/7, non-squarefree) plus 40 random fractions of height up to 5,000. 140 of the 1,336 fibres are outside ChatGPT's 1,200. This is an independent proof of the global identity (1,162 fibres suffice). Negative control: changing one coefficient of U by 1 makes all 3 test fibres fail. |
| (1') "The complete admissible I-alpha source after the reflected trace is the zero set of H" | **Correct as a necessary condition**, given C_T != 0 at every admissible point (round 3, [Q]). |
| H = (D-1)^3 (2D^2+3D+2) (sextic)^2 F, deg F = 422 | **Correct** [X] (up to the scalar 10). |
| (2) F irreducible over Q (one Galois orbit of 422 points) | **Correct** [X]: FLINT factors F over Z directly as irreducible; the modular subset-sum certificate at 1009, 1013, 1019, 1021, 1031 reproduced with my own code (same factor degrees; intersection {0, 422}). |
| (3) The small factors give no admissible trace zero | **Correct** [X, P, Q]. Quadratic: T(T-1)(T-D) C_T U = 0 mod C (no scale guard needed). Sextic: with my own scale numerator A (11x12 Sylvester minors, content T^21 (T-1)^5 D^22 (D-1)^8 removed, bidegree (24,12) as in round 3) T(T-1)(T-D) A C_T U and ... J are 0 mod C; without A they are not. Relies on A != 0 at admissible points (c = A/B, B != 0: round 3 [Q]). |
| Coordinates on the 422-orbit: unique candidate T = t*(D) above each root of F | **Correct** [X, P]: over Q[D]/F, C_18 != 0, U_17 != 0 and (C_18 U_17 T - (C_18 U_16 - C_17 U_17)) U = U_17^2 C exactly, i.e. (T - t*) U = (U_17/C_18) C. At the degree-one place also C(D,t*) = 0, U(D,t*) != 0, C_T != 0 [M]. |
| (4) At each point both eigenline assignments fail the II-beta opening; lifted to characteristic 0 | **Correct** [M, P]: my two independent implementations (Python on the laptop; the Julia version was written but not run) of the degree-one place D = 522782 at p = 1,000,003 reproduce ChatGPT's point (T, c, w) = (50292, 667878, 710653), tau = 0, both assignments: deg r = 3 with unit X^3 coefficient and gcd_X(r, q) = 1; the deletion control (X = 958052, q = 172801) is reproduced. The lifting argument is valid [P]; with F irreducible one place suffices. The Julia six-orbit run was not done (not needed). |
| Overall: I-alpha / II-beta excluded over every field of characteristic 0 | **Correct, given the quoted inputs** (Section 4 below). |

## 2. Details

### 2.1 Claim (1a): the identity on fibres, with my own C, scale and trace

**Own derivation of the source [X].** `code/common.jl`, `code/derive.jl` (log `logs/derive.log`). From the recurrence of
bb/README "Moments of the scalar identity" with n_j = j(j-1) (3 <= j <= 6): solve rows 5, 6 for s, beta, rows 4, 3, 2
for n_2, n_1, theta; theta-reconstruction P(c) (degree 6) and the j = 1 row Q(c) (degree 7), with the six-moment matrix
i!j!/(i+j+2)! inverted exactly and the kernel polynomial K computed from its definition (K in span(t..t^7),
B(K, t^j) = 0 for j = 1..6, K'(0) = 1). Results: K' = 1 - 54t + 675t^2 - 3300t^3 + 7425t^4 - 7722t^5 + 3003t^6,
K(1) = 1, kappa = B(K,1) = 1/56; s, beta, n_0..n_6 equal those of ia.json; Res_c(P,Q) has bidegree (64,45) and
factors as T^21 (T-1)^6 D^21 (D-1)^7 times one irreducible factor of bidegree (36,18), **equal to the ia.json curve
exactly (ratio 1)**. FLINT factors that curve over Q: irreducible. The cleared moments n_j D^2 T^2 (j = 1..6) have
bidegree (2,2).

**Trace [X].** `code/fibres.jl`. For rational D0 with C(D0,T) of degree 18 and squarefree, I factor C(D0,T) over Q and,
in each factor field, compute: the scale c as the root of gcd_c(P, Q) (required linear; this is *not* ChatGPT's cofactor
formula A/B), f from the six moments c^j n_j, z = 1 - cT, v = D_z f, the opposite plane as the kernel of the rows
B(f,.), B(tf,.), B(Jf,.), B(v,.) (the one-end form of README Section 9; ChatGPT uses f, v, Jf, Jv; the spans agree,
since Jv = (t-z)f - Jf + z f'(0) K), H and T_0 as in bb/README, L = T_0 H^{-1}, (S+I) on the plane with membership
checked, t = tr(S+I), b = tr(L(S+I)), tau = det(bI - tL). Then I test tau U(D0,T) = H(D0) C_T(D0,T) exactly in the
field, with H and U read from ia-inverse.txt.gz (SHA-256 of the text e39d6929..., as stated) and C_T the T-derivative
of the ia.json curve (original leading coefficient).

Results (`logs/ws/fib_A.log`, `fib_B.log`, `fib_C.log`, `fib_rand.log`): enum 0..699: 696 accepted; 700..999: 300; 1000..1299: 300; random list (`logs/ws/fr_random.txt`, seed 20261211): 40. Total 1,336 accepted fibres, 24,048 distinct zeros, 0 identity failures. The only rejected fractions are 1/2, 3, 5/3, 11/7 (C(D0,T) not squarefree), exactly ChatGPT's four unused fractions. 2-10 s per fibre on one core.

**Negative control [X].** With U_5's coefficient of D^99 increased by 1 (`PERTURB=1`), the identity fails on all three test fibres D0 = 2, -2, -1/2 (`logs/ws/fib_neg.log`).

### 2.2 Claim (1b): the pole bound and the global conclusion [P, X]

Line by line:
- deg D = [Q(C):Q(D)] = deg_T C = 18 and deg T = deg_D C = 36, since C is irreducible over Q [X].
- deg c = 18 [X]: Res_T(P,Q) factors as one irreducible R(D,c) of bidegree (18,18) times factors in D alone
  (D, D-1, 3D-5, 7D-11) and in c alone (c, a quartic). The image of the source curve in the (D,c) plane is
  irreducible, lies in Res_T(P,Q) = 0, and is neither vertical nor horizontal, so it is R = 0 (also checked:
  R(D,c) = 0 at the place below). Since deg_c R = 18 = [Q(C):Q(D)], Q(D,c) = Q(C), hence deg c = deg_D R = 18.
- f up to the scalar function D^2 T^2 c (tau is unchanged by f -> lambda f, lambda a function, because v scales
  with f and L is unchanged [P]): coordinates are sums of (bidegree (2,2) polynomial in D,T) * c^{j-1}, j <= 6, with
  constant coefficients. Poles <= E := 2(D)_inf + 2(T)_inf + 5(c)_inf, degree 36 + 72 + 90 = 198 = d_f. z = 1 - cT has
  poles <= Z := (c)_inf + (T)_inf, degree 54 = d_z; v = D_z f is linear in f with coefficients 1 or z, so poles <= E + Z.
- With the fixed pivot (columns 1..4, minor Delta), I re-derived the bidegrees: cofactor kernel vectors (2,2); H, T_0
  entries (3,2) or (2,3); d = det H and L_* = T_0 adj H (5,5); S_* (7,7) with S + I = S_*/(d Delta); then
  tau = Delta det(tr(L_* S_*) I - tr(S_*) L_*) / (d^4 Delta^3), numerator and denominator of bidegree (26,26) [P].
  Both are functions with poles <= M := 26E + 26(E+Z), deg M = 26(2*198+54) = 11,700, so
  (tau)_inf <= div(den) + M has degree <= 11,700 [P].
- U has deg_D <= 477 (478 coefficients), deg_T <= 17; H C_T has deg_D <= 439 + 36 = 475, deg_T <= 17 [X]; so both have
  poles <= 477(D)_inf + 17(T)_inf, degree 8,586 + 612 = 9,198.
- Poles of tau U - H C_T <= (tau)_inf + 477(D)_inf + 17(T)_inf: degree <= 11,700 + 9,198 = **20,898** (correct).
- Zeros: each accepted fibre gives 18 distinct smooth affine points (C(D0,T) squarefree of full degree, so C_T != 0
  there), at which the function is regular (every division in the fibre computation is by a nonzero element of each
  factor field) and zero. Points on different fibres differ. 1,162 fibres would suffice (18*1,162 = 20,916 > 20,898);
  ChatGPT's 1,196 give 21,528.
- Global: Q(C) is a field (C irreducible over Q). If C splits geometrically, its components are Galois conjugate and
  the function, defined over Q, is either zero on all of them or nonzero on all; on each component zeros <= poles;
  summing gives <= 20,898 < 21,528. Hence tau U = H C_T in Q(C). **ChatGPT's argument is correct.**
- Use: at an admissible point P, tau(P) = 0 with tau regular (the physical opposite plane has rank four and invertible
  H, so the construction is regular at P and agrees with the rational function), U(P) finite, and C_T(P) != 0
  ([Q] round3.md, "Both node projections on the I-alpha source"); hence H(D(P)) = 0.

### 2.3 Claim (2): H and the irreducibility of F [X]

`code/factorH.jl`, `logs/factorH.log`. H = 10 (D-1)^3 (2D^2+3D+2) (36D^6-60D^5-39D^4+20D^3+321D^2-470D+200)^2 F exactly;
FLINT's factorization of H over Z gives exactly these factors with these multiplicities, the degree-422 factor equal to
the archived F (content 1). F is irreducible by a direct factorization over Z (0.2 s) and by the modular certificate:
my own factorizations mod 1009, 1013, 1019, 1021, 1031 give the same squarefree degree lists as round5.log, and the
intersection of the subset-sum sets leaves no proper degree (the leading coefficient of F is nonzero at each prime, so a
rational factorization reduces to one modulo p). At 1,000,003 F is squarefree with factor degrees 1, 2, 4, 81, 128, 206.
gcd(F, F') = 1 and F is coprime to (D-1), the quadratic and the sextic, so every root of F is a simple root of H.

### 2.4 Claim (3): the small and multiple fibres

The valuation argument is correct [P]: at an admissible P above a root of a factor occurring e times in H,
C_T(P) != 0 makes D - D(P) a uniformizer, ord_P H = e (the factors of H are pairwise coprime and squarefree),
ord_P tau >= 1, hence ord_P U <= e - 1; for e = 2 this means U(P) != 0 or dU/dD = J/C_T != 0 at P, i.e. J(P) != 0.
D = 1 is excluded by the guard (D-1) != 0 ([Q] bb/README "I-alpha").

`code/fibre_algebra.jl` (log `logs/ws/fibalg3.log`) and `code/subres.jl` (`logs/ws/subres.log`), exact over Q[D]/q: quadratic, e = 1: T(T-1)(T-D) C_T U = 0 mod C(D,T) [X] (C is not squarefree over this field, which the argument tolerates). Sextic, e = 2: the same product is not 0 mod C for U or J; with my own A: T(T-1)(T-D) A C_T U = 0 and T(T-1)(T-D) A C_T J = 0 mod C [X]; sanity B^6 P(A/B) = 0 mod C. So ChatGPT's guard G (with A) is needed and correct.

### 2.5 The unique candidate above each root of F

The argument (deg (T-t*)U = 18, leading coefficient U_17, so C | (T-t*)U forces C(D,t*) = 0 and every other root to be a root of U; admissible zeros above F have U != 0 by e = 1) is correct [P]. My exact check (`code/fibre_algebra.jl` with ONLY_SUPPORT=1, `logs/ws/support.log`, 357 s, no division in the degree-422 field): C_18 != 0 and U_17 != 0 in Q[D]/F, and (C_18 U_17 T - (C_18 U_16 - C_17 U_17)) U = U_17^2 C holds exactly in (Q[D]/F)[T] [X]. Since U_17 != 0, this gives C(D,t*) = 0 and shows that every other root of C above a root of F is a root of U. [M] at the degree-one place: C(D,t*) = 0, U(D,t*) != 0, C_T(D,t*) != 0.

### 2.6 Claim (4): the opposite tests and the lifting

**Second implementation in Python [M]** (`code/placecheck_py.py`, `logs/placecheck_py.log`; different row set for the
opposite plane (f, v, Jf, Jv), own gcd and elimination code): at p = 1,000,003, D = 522782 is a simple root of F
(F' = 297810 mod p); t* = 50292 with C(D,t*) = 0, U(D,t*) != 0, C_T(D,t*) != 0; P has full degree 6 and
gcd(P,Q) is linear with root c = 667878; the source identity (D_y + I)(D_z f + s f) = beta f holds; rank four,
invertible H, membership; tau = 0; t != 0; w = b/t = 710653, Y = 556011 (distinct). For both assignments the
twelve joint moments vanish; the opposite scalar identity holds for "w simple" and fails for the other; deg r = 3
(X^3 coefficient nonzero), deg q = 5, gcd(r, q) = 1. Deletion control: r alone has the root X = 958052 in F_p,
where q = 172801. All of this agrees with round5.md and round5.log.

ORBIT-RESULTS

**The lifting argument [P].** F is irreducible and D = 522782 is a simple root of F mod p, so K = Q[D]/F embeds in Q_p
with D -> the Hensel lift. All quantities used (t*, the gcd for c with unit leading coefficient of P, a kernel basis
from a unit 4x4 minor, H^{-1}, t^{-1}, (w - Y)^{-1}, g_1^{-1}) have unit denominators, so they are p-integral and
reduce to the residue computation; tau, the eigenvalues and the normalized eigenvectors g do not depend on the
basis chosen for the plane, so the residue computation (with whatever pivots the code uses) is the reduction of the
characteristic-0 one. For each assignment r has unit X^3 coefficient, so every root X of r in an algebraic closure of
Q_p is integral and reduces to a root of r-bar; a common root of r and q would reduce to a common root of r-bar and
q-bar, contradicting gcd = 1; X = infinity is excluded by the nonzero X^3 coefficient. Hence gcd_X(r,q) = 1 over K
for both assignments (gcd is invariant under field extension), which transports to every root of F by the
Q-isomorphisms K -> Q(delta_i). Both assignments (w, Y in K since tau = 0 and t != 0 give the eigenvalue b/t in K) are
covered. r and q are necessary for any II-beta opposite opening: I re-derived from the opening data of README
Section 3 that r = D h5 - S h4 + P h3 is the 3x3 Hankel determinant of h_1..h_5 (vanishing for any sequence with a
two-term recurrence), and that A + cB = D(6h5 - 15c h4 + 10c^2 h3) = 0, G + cE = D * (the twice-integrated identity)
= 0, hence q = AE - BG = 0 [P]. **The exclusion of the 422-point orbit is correct.** The six-orbit [M] check is not
needed for the argument (one place suffices once F is irreducible); round5.md says this implicitly.

## 3. Corrections and remarks

1. No error affecting a conclusion found. 2. The sextic test needs the scale numerator A in the guard (checked). 3. One place suffices for (4) once F is irreducible; the six residue orbits are extra [M]. 4. The four unused fractions all have non-squarefree fibres (C(D0,T) has repeated roots), consistent with the Res_T(P,Q) factors 3D-5, 7D-11.

## 4. What the exclusion rests on (not checked here)

- [Q] README.md Section 1 and Section 11 sources: tight cuts, opening classification into I-alpha, I-beta, II-alpha,
  II-beta (including the characteristic-0 treatment of gamma).
- [Q] README.md Section 3: the stage-row identities of the openings (beta: N((t-x)h) proportional to F(h),
  N(J^2 q) = 0; II: F(h) = h(k) - a h(1), a = k^3(6k^2-15k+10)). I re-derived only the consequences r, q from them.
- [Q] README.md Section 9 (all [P] there, not re-derived): the planes <f, D_z f>, f determined by the stage-nine row
  through B(Jf, .), the opposite plane as the kernel of four rows, invertibility of H, L with eigenvalues the opposite
  nodes and left eigenvectors the node eigenlines, the opposite scalar identity and its determinant form, rank four.
- [Q] bb/README.md "Moments of the scalar identity" (the recurrence rows j = 1..6, used here as stated) and "I-alpha"
  (normalization n_j = j(j-1), d != 0, and DT(D-1)(T-1)(D-T) != 0), plus the earlier exclusions of zero nodes, pure
  direction, vertical, rank-loss and exceptional charts that leave only the chart with this normalization.
- [Q] round3.md: C_T != 0 (and C_D != 0) at every surviving I-alpha point, which in turn rests on round three's
  exclusion of the critical fibres by the opposite trace; the global scale formula; the excluded sections.
  The identity argument needs C_T(P) != 0 at every admissible P; without it points with C_T = 0 would not be covered.
- [Q] round4.md: that the reflected trace is a necessary condition in the form used (Section 9) — the bidegree and
  degree counts themselves were re-derived here.
- The other check of this round (checker B, `realization/checks/o14_round5_b/`) is separate; I did not read it.

