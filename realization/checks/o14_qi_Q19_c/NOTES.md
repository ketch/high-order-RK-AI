# Fixed opening fibres of the branch-2 regular curve: independent check (c) of ChatGPT's exclusion

Date: 2026-12-13. One checker (AI agent). Not peer reviewed. Verdicts: `CHECK.md`.

Source checked (read only): `cgpt/order14-24/interior/last_pair/README.md`, section "A1. Fixed opening fibres and orders
at their branches", first paragraph, and its program `fixed_bases.py` (read to understand the method; not run, not
imported). Context: FINDINGS 231, 251; `realization/checks/o14_branch2_a/` (reran ChatGPT's code), and
`realization/checks/o14_qi_Q19_b/` (NOTES.md "Open": the exclusion was not checked at the bases 12-15).

Labels: [P] proved here by hand; [X] exact computation with my own code (over Q, a number field, or a finite field
when the conclusion follows exactly by a [P] lemma); [M] modulo a prime only; [Q] quoted, not checked here (location
given); [R] rerun of someone else's program (none here).

## Notation

- k, x: normalized opening parameters of ordinary II-beta (k = c_6/c_4, x = c_9/c_4, physical scale c = c_4 != 0)
  [Q: `o14_branch2_a/CHECK.md`, notation]. C(k, x): the regular curve, bidegree (48, 29); v = (v_1, ..., v_5): the
  regular shape, bidegree (14, 8); h, q: the distinguished quintic and the cofactor quartic of the opening plane; all
  from `data/regular_polys.txt` (lines 1, 2-6, 7-12, 13-18), written by the team's rebuild
  `realization/checks/o14_branch2_b/jl/regular.jl` from the README definitions.
- (A_i, B_i), i = 1..6: the flag minors of the pencil f = h + lambda q (the flag equations are A_i + lambda B_i = 0);
  A_i = d_i m, B_i = d_i n with m, n coprime; d = gcd of the d_i (a (3,3) curve); f* = n h - m q. Rebuilt in
  `code/flagdata.jl` as in `regular.jl`. [X] The content of f* is 1 and v = f* exactly, so v_5 = n.
- Q_2(v) = [v, tv, t^2 v, Jv, tJv, J^2 v] (7 x 6, rows t^1..t^7, J = integration from 0); m_0..m_6 its raw signed
  maximal minors (row j+1 deleted, sign (-1)^j); K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7 the end
  polynomial; a_i = K_{i+1} m_i; Phi(c) = sum_{i=0}^6 a_i c^i the scale sextic.
- Disc_6(a_0, ..., a_6) = Res_c(Phi, Phi')/a_6, the homogeneous discriminant of the binary sextic (up to sign);
  Disc_5 likewise for a quintic. D(k, x) = Disc_6(a_0(v(k,x)), ..., a_6(v(k,x))) ("raw" discriminant, x-degree
  <= 480); D = v_1^10 v_5^5 D_* (README "A1. Degree on the curve of shapes").
- Base: one of the sixteen irreducible polynomials L(k) of `boundary-bases.json` ("index" = position from 0 in that
  file); alpha a root, K0 = Q(alpha). W_0 = C(alpha, x) in K0[x].
- Place (p, k0): a prime p and k0 in F_p with p not dividing lc(L), L(k0) = 0 mod p, L'(k0) != 0 mod p.
  Bar denotes reduction at the place (alpha -> k0).
- "Admissible end" on a fibre: an end of the regular family with opening (alpha, x0), x0 finite, guards k, k-1, x
  nonzero, outer coefficients f_1 f_5 != 0, rank Q_2(f) = 6 and a repeated nonzero root c of Phi [Q: README A1 and
  `interior/end_checks/README.md`; `o14_branch2_a/CHECK.md` steps (A)-(C)].

## 1. Audit of the argument [P]

**Claim (README).** For each of the fourteen bases other than k = 0, 1: after removing from W_0 (by exact division
over K0) factors whose roots kill an opening guard or all seven cofactors, the remainder W has full degree at a
degree-one place and is coprime there to the homogeneous sextic discriminant; hence no admissible end on the fibre.

**Lemma 1 (place lemma).** Let L in Z[k] be irreducible with root alpha, W, E in K0[x] with coefficients written as
polynomials in alpha of degree < deg L with rational coefficients. Let (p, k0) be a place as above, suppose all
these rational coefficients have denominators prime to p, deg Wbar = deg W, and gcd(Wbar, Ebar) = 1 in F_p[x]. Then
gcd(W, E) = 1 in K0[x]: W and E have no common root in any extension of K0.

Proof. Since k0 is a simple root of Lbar and lc(L) is a p-adic unit, Hensel's lemma gives a unique alpha_p in Z_p
with L(alpha_p) = 0 and alpha_p = k0 mod p; alpha -> alpha_p is a field embedding s of K0 into Q_p. The images W^s,
E^s have coefficients in Z_p and reduce to Wbar, Ebar. If h = gcd(W, E) had positive degree, h^s would divide both;
let xi be a root of h^s in an algebraic closure of Q_p. The leading coefficient of W^s is a unit (degree is kept),
so W^s / lc is monic over Z_p and xi is integral; its residue is a common root of Wbar and Ebar, so their gcd is
not 1. Contradiction. []

Remarks. (i) Only "k0 is a simple root of Lbar and p does not divide lc(L)" is needed; p may divide disc(L) (other
primes above p may ramify), and no maximal-order computation is needed. (ii) Ebar may drop degree or even vanish
(then the gcd is Wbar and the test fails, as it should); only W needs full degree. (iii) The statement concerns one
embedding, but gcd(W, E) = 1 is a statement over K0, so all deg L conjugate fibres are covered at once (the
equations are rational, so a conjugate opening alpha' is the image of alpha under an automorphism of Qbar).

**Lemma 2 (repeated nonzero scale forces Disc_6 = 0; degree-drop conventions).** If (a_0, ..., a_6) != 0 and
Phi has a repeated root c0 != 0, then Disc_6(a) = 0. Proof: if a_6 != 0, Disc_6 = Res(Phi, Phi')/a_6 = 0. If
a_6 = 0 != a_5: [X] Disc_6(a_0..a_5, 0) = -a_5^2 Disc_5(a_0..a_5) identically (`code/controls.jl`, exact over
Q[a]), and Disc_5 = 0 at a quintic with a repeated root. If a_6 = a_5 = 0: [X] Disc_6(a_0..a_4, 0, 0) = 0
identically. [] These are exactly the README's conventions ("a quintic specialization contributes the square of its
leading coefficient times its discriminant; a degree drop of at least two contributes zero"). The test is
conservative: Disc_6 also vanishes for a repeated root at c = 0 and for a double drop, so a failure would not by
itself mean an admissible end, while a pass excludes them. Since D = v_1^10 v_5^5 D_*, coprimality with D (which
both ChatGPT and I test) is stronger than with D_*.

**Which roots may be removed, and why.** C(alpha, x) = G W exactly. A root x0 of W is tested directly. Every root of
G must be shown not to be an admissible end. The README's reason ("kills an opening guard or all seven cofactors")
is complete only where the true quintic at (alpha, x0) is proportional to v(alpha, x0). I classified every removed
root exactly (`code/classify2.jl`, Section 3 below); the classes and the reasons are:

| class (assigned in this order) | why not an admissible end | label |
|---|---|---|
| x = 0 | chart guard x != 0 | [Q] guard list (`end_checks/remaining.json`, "nonzero") |
| q = 0 (all coefficients of q vanish; there also n = 0, so v = 0, and all flag minors vanish) | the regular parametrization degenerates; v = 0 says nothing about the quintic | **not covered by the fixed-fibre test**; ChatGPT's one-end analysis removes q = 0 at fixed points [Q: `interior/README.md`, "Fibres over isolated base points"] |
| d = 0 (the (3,3) curve) | all flag minors vanish | none occur |
| m = n = 0 off the cubic | free pencil over the point (isolated pencil base); v = 0 | **not covered by the fixed-fibre test**; excluded by the isolated-pencil verifier [Q: `end_checks/README.md`, "three isolated pencil bases", degrees 10, 3, 2] |
| n = 0, m != 0, d != 0, q != 0 | flag equations d_i(m + n lambda) = 0 have no finite solution; the only pencil member solving them is q, of degree <= 4, so f_5 = 0 | [P], given [Q] that the quintic lies in the pencil {h + lambda q} plus q (`o14_branch2_a/CHECK.md` (A)) |
| n != 0, v_1 = 0 | f is proportional to f* = v (content 1), so f_1 = 0 | [P], [X] |
| n != 0, all seven cofactors vanish | rank Q_2(f) < 6 | [P] (no such roots occur after the guard divisions) |

So the guard divisions are sound for every root at which the quintic is proportional to v; the roots of the
classes q = 0 and m = n = 0 (all on the bases 1, 8, 10, 11, 14) are removed by the program as "v_1 = 0" although
the quintic there is not v (v vanishes identically); their exclusion rests on separate one-end results that this
check did not verify. In particular the README sentence "This includes shapes on those fibres whose own two outer
coefficients are units" is true for the regular family (the ends with n != 0), not as a statement that the
fixed-fibre test examines every quintic of the opening plane over these fibres. The m = n = 0 roots lie exactly on
the bases 8, 11, 14, which are the three isolated pencil bases of the README (degrees 2, 3, 10) [X for the
location, Q for their exclusion].

**Points at x = infinity.** Not covered by the test (W has only finite roots), and they need not be: x = c_9/c_4 is
a finite physical ratio (c_4 != 0) [Q: chart definition], so no end has x = infinity. Degree drops of C(alpha, x)
occur only at base 8 (degree 24, five roots at infinity) and at k = 1 (degree 28; a forbidden opening).

**Simple places.** My test (`place_test` in `code/ff.jl`) asserts p does not divide lc(L) or any denominator of L, W,
the removed factors, v, the minors or Disc_6; k0 is a simple root of Lbar; deg Wbar = deg W. All 14 places used by
ChatGPT (`interior/checks.log`, lines 1053-1113) pass these assertions, so they are valid degree-one places in the
sense of Lemma 1. Two further places per base were chosen by my own enumeration (next prime with a simple root, and
a prime above 10^6).

**k = 0, 1.** Forbidden openings (guards k, k-1) [Q: guard list]. Nothing to test.

## 2. Method (own code)

`code/ff.jl`, driver `code/run.jl`.

1. W_0 = C(alpha, x): coefficients reduced modulo L in Q[alpha] (exact).
2. Guard divisions, for G in (x, v_1, v_5, all seven cofactors), repeated while possible:
   - candidate g = monic gcd(W, G) in K0[x] from a modular gcd: for primes p just above 2^61 with Lbar squarefree,
     factor Lbar into irreducibles, compute the gcd in each finite field F_p[t]/(Lbar_j) (FLINT `fq_nmod`), combine
     by the Chinese remainder theorem in F_p[t]/(Lbar); keep primes of minimal gcd degree; combine primes by CRT and
     rational reconstruction until two successive reconstructions agree;
   - **exact verification over K0** (the only step the conclusion uses): g monic, W = g Q with zero remainder,
     g Q = W multiplied back coefficientwise, and G = 0 mod g (for the rank case: v_i reduced mod g and all seven
     universal minors evaluated in K0[x]/(g) are zero). Then W := Q.
   The modular part only proposes candidates: a wrong candidate fails the exact check, and a missed division can only
   make the final test fail, never pass.
3. Place test at (p, k0): Wbar from the exact W; vbar_i(k0, x) reduced modulo Wbar; the seven minors (own universal
   polynomials in v_1..v_5, 10/6/3/3/3/3/4 terms) and Disc_6 (246 terms) evaluated in F_p[x]/(Wbar); then
   gcd(Wbar, Dbar mod Wbar). As a second, independent route (ChatGPT's): Dbar(x) interpolated from its values at
   x = 0..480 (bound 10 * 48) and gcd(Wbar, Dbar) computed; the program asserts the two agree modulo Wbar.
   Also reported: deg Wbar, squarefree degree, and the number of distinct residue roots of Wbar off the guards and
   off rank loss (ChatGPT's "distinct guarded rank-six shapes").

Reused team material: the curve C, the shape v, h and q (`data/regular_polys.txt`, from `o14_branch2_b/jl/regular.jl`;
the same file as `o14_qi_Q19_b/data/`); the base list `data/boundary-bases.json` (copy of ChatGPT's file); the
Julia/Nemo environment of `o14_qi_Q19_b`; the flag-pair construction follows `regular.jl` (re-implemented in
`code/flagdata.jl`). The cofactors, discriminant, number-field arithmetic, modular gcd and place test are my own
code; no code of `o14_qi_Q19_b` (`universal.jl`, `nf.jl`) was used.

## 3. Results

### Fixed-fibre test [X, P]

| index | L | deg C(alpha,x) | removed roots (relative degree, with multiplicity) | surviving deg W | ChatGPT's surviving degree | places (p, k0), all PASS | guarded rank-six residue roots (mine / ChatGPT) |
|---:|---|---:|---|---:|---:|---|---|
| 0 | 2k-1 | 29 | n=0: 9 | 20 | 20 | (1009,505)*, (1013,507), (1000003,500002) | 20 / 20 |
| 1 | 2k-3 | 29 | x: 3, q=0: 14 | 12 | 12 | (1009,506)*, (1013,508), (1000003,500003) | 12 / 12 |
| 2 | 3k-5 | 29 | x: 3, n=0: 2 | 24 | 24 | (1009,338)*, (1013,677), (1000003,333336) | 24 / 24 |
| 3 | 6k-5 | 29 | x: 7 | 22 | 22 | (1009,169)*, (1013,845), (1000003,166668) | 22 / 22 |
| 4 | k | - | forbidden opening | - | forbidden | - | - |
| 5 | k-1 | - | forbidden opening | - | forbidden | - | - |
| 6 | k-2 | 29 | x: 3, v1=0: 2 | 24 | 24 | (1009,2)*, (1013,2), (1000003,2) | 24 / 24 |
| 7 | 3k^2-3k-1 | 29 | n=0: 9 | 20 | 20 | (1009,109)*, (1013,121), (1000003,250324) | 20 / 20 |
| 8 | 6k^2-15k+10 | 24 | x: 1, q=0: 16, m=n=0: 3 | 4 | 4 | (1009,180)*, (1013,38), (1000037,741661) | 4 / 4 |
| 9 | 6k^2-9k+1 | 29 | n=0: 4 | 25 | 25 | (1019,700)*, (1033,27), (1000033,741788) | 25 / 25 |
| 10 | 9k^2-23k+15 | 29 | q=0: 14 | 15 | 15 | (1013,25)*, (1021,521), (1000003,188159) | 15 / 15 |
| 11 | 18k^3-39k^2+25k-3 | 29 | q=0: 7, m=n=0: 8 | 14 | 14 | (1013,411)*, (1019,859), (1000003,204368) | 14 / 14 |
| **12** | degree 8 (108k^8...) | 29 | n=0: 1 | **28** | 28 | (1009,696)*, (1013,338), (1000003,907608) | 28 / 28 |
| **13** | degree 8 (60912k^8...) | 29 | x: 1 | **28** | 28 | (1013,310)*, (1049,806), (1000037,151169) | 28 / 28 |
| **14** | degree 10 (81648k^10...) | 29 | m=n=0: 4 | **25** | 25 | (1009,358)*, (1013,395), (1000033,299280) | 25 / 25 |
| **15** | degree 16 (22009688064k^16...) | 29 | v1=0: 1 | **28** | 28 | (1009,451)*, (1013,5), (1000003,595937) | 28 / 28 |

\* = ChatGPT's place from `interior/checks.log`; it is also the first place my own enumeration finds.
At every place: deg Wbar = deg W, Wbar squarefree, gcd(Wbar, Dbar) = 1 by both routes; deg Dbar = 480 (400 at
base 8). Logs: `logs/small1.log` (0-5), `logs/small2.log` (6-8), `logs/small3.log` (9-11), `logs/b12.log` ...
`logs/b15.log`. The removed-root classes are from `logs/classify2.log`; per-factor details in `logs/classify.log`.

Cost [X]: the exact part takes 0.2-3 s per base, including the degree-16 base (the modular gcd needed 8 primes,
12 at base 15 with coefficients of up to 233 bits); each run is dominated by Julia start-up and compilation (about a
minute). Total under 15 core-minutes on the workstation, peak memory under 1 GB. The generic Euclidean gcds over
number fields that stopped `o14_qi_Q19_b` are avoided by computing gcd candidates modulo primes and only verifying
divisibility exactly.

### Comparison with `o14_qi_Q19_b` [X]

At the ten non-forbidden finite bases it fully enumerated (all except 12-15 and k = 0, 1), the centre structure of
C(alpha, x) in its logs (`o14_qi_Q19_b/logs/bases/*.log`) matches mine root for root: its skipped simple centres
("V(r) nonzero, v1 v5 D != 0") have total relative degree equal to my surviving deg W at every base (20, 12, 24,
1 + 21, 24, 20, 4, 25, 15, 1 + 13), and its multiple centres have the multiplicities of my removed classes (e.g.
k = 3/2: x-centre multiplicity 3 = my x: 3, centre multiplicity 14 = my q=0: 14; factor 8: multiplicities 1, 3, 16
and five roots at x = oo = my x: 1, m=n=0: 3, q=0: 16 and the degree drop 29 - 24; factor 11: 7 and 8 = my q=0: 7,
m=n=0: 8). At k = 1 (run as a control with the opening guard ignored): its simple centre of degree 7 = my W of
degree 7, its multiplicities 14 and 7 and one root at infinity = my v1: 14, x: 7 and deg C(1, x) = 28; my test passes
on W there. At the targeted bases its data agree too: factor 12 has one simple centre with v_5 = 0 (= my n=0: 1);
factor 14 has the multiplicity-4 centre (= my m=n=0: 4). Q19_b's numbering of factors 8-15 is that of
`boundary-bases.json`; note that the internal "base 0..6" numbering inside its `norms.jl` lists the seven linear
factors in a different order (k, k-1, 2k-1, 2k-3, 6k-5, 3k-5, k-2), which does not affect its CHECK.md.

Q19_b's statement that no place with v_1 v_5 units, rank six and a repeated nonzero scale exists at its twelve
bases (CHECK.md, "Fixed-fibre side remark") concerns places of the normalization, including places above the
removed q = 0 and m = n = 0 points (its "no repeated scale" and "rank loss" leaves there); the fixed-fibre test
concerns the ends of the regular family. Both agree that nothing admissible survives at those bases.

### Controls

- [X] Discriminant conventions (`logs/controls.log`): Disc_6(a_0..a_5, 0) = -a_5^2 Disc_5 and Disc_6(a_0..a_4, 0, 0)
  = 0 identically; 20 random sextics with a planted double nonzero root, 20 quintics (degree drop one) with a planted
  double root, and 20 sextics with a double root at 0 all give Disc_6 = 0; for 20 random sextics, Disc_6 = 0 exactly
  when gcd(f, f') != 1.
- [X] Own universal minors equal direct 7 x 6 rational determinants at 10 random shapes, and the signed cofactor
  vector annihilates the six columns; K satisfies B(K, t^j) = 0 (j = 1..6), K(1) = 1, K'(0) = 1.
- [X] Degree drop: at k = 1/2 the leading coefficient of W has numerator primes 17 and 173; the places (17, 9) and
  (173, 87) are rejected ("degree drop of W at the place").
- [X] Planted repeated nonzero scale (positive control): D_*(1/2, x) over Q factors as (degree 1)^27 (degree 2)^27
  (degree 279); the degree-279 factor P is coprime to m_0, m_6, v_1, v_5, so at each of its roots the sextic has
  full degree, nonzero constant term, rank six and Disc_6 = 0, i.e. a repeated nonzero root. Planting W * P on the
  fibre k = 1/2: the test FAILS at (1009, 505), (1013, 507), (1000003, 500002) with gcd degree 279, by both routes.
  Planting W times a removed v_5 factor: FAILS with gcd degree 3.
- [X] Deletion controls (`logs/ctl_*.log`): at base 15, skipping the v_1 division leaves the root with n != 0 and
  v_1 = 0 in W, and the test FAILS (gcd degree 1) at all three places, as it must (D contains v_1^10). Skipping the
  v_5 division at base 0 makes the rank division remove the same nine roots (v = v_1 t there, rank 3) and the test
  passes; skipping v_1 at base 14 lets the v_5 division remove the same four roots; skipping x at base 13 lets the
  v_1 division remove it. These show that the removed roots are killed by several guards at once, not a defect.
- [X] Exact data checks: the rebuilt flag pair satisfies A_i n = B_i m for all i; f* has content 1 and equals the
  loaded v; d has bidegree (3, 3), as the README states.

## 4. Errors or gaps found in ChatGPT's text and code

1. **Unstated dependency (documentation; minor to moderate).** The README removes factors "if its roots kill an
   opening guard" and says the exclusion "includes shapes on those fibres whose own two outer coefficients are
   units". On bases 1, 8, 10, 11 and 14, removed roots of total relative degree 66 with multiplicity (14, 19, 14,
   15, 4; 165 geometric roots counted with multiplicity) are points where the whole shape v vanishes (q = 0, or m = n = 0 at the three isolated pencil bases).
   There "v_1 = 0" is an artifact of the parametrization; the quintics of the opening plane at those points are not
   examined by `fixed_bases.py`. Their exclusion needs the separate one-end results ("isolated pencil bases";
   removal of q = 0 in "Fibres over isolated base points"), which the paragraph does not cite. No counterexample:
   the conclusion "no admissible end of the regular family on these fibres" holds, and branch 2 is unaffected if
   those quoted results hold. Suggested fix: restrict the statement to ends with n != 0 (equivalently v_5 != 0,
   since v_5 = n) and cite the pencil-base and q = 0 exclusions for the rest.
2. No error found in `fixed_bases.py` as read: divisions are exact over the number field (sympy `exquo`, gcds by
   `fibre_gcd`), the place loop accepts any valid place that passes (sound by Lemma 1), places are simple roots, the
   degree is checked, and a failure at all places raises an error. ChatGPT's places satisfy all conditions of Lemma
   1 (checked by my code). I did not check its C helper `jets.c` (the discriminant interpolation) or the input file
   `regular-normal`; my computation replaces both.
3. The conventions in the README (quintic, double drop, interpolation bound 10 * 48 + 1 = 481 points) are correct
   [X, P].

## 5. Reproduction

Workstation, Julia 1.10, Nemo 0.57.2 (environment copied from `o14_qi_Q19_b`). In a folder containing
`data/regular_polys.txt`, `data/boundary-bases.json` and the files of `code/`:

- `FF_PLACES="0@1009:505,...,15@1009:451" julia --project=env run.jl regular_polys.txt boundary-bases.json 0 1 ... 15`
  (the full place list is in `code/launch.sh`; `launch.sh CPU NAME IDX...` is the detached, pinned, memory-capped
  launcher used).
- `julia --project=env classify2.jl regular_polys.txt boundary-bases.json 0 1 2 3 6 7 8 9 10 11 12 13 14 15` (and
  `classify.jl`, same arguments, for the per-factor details).
- `julia --project=env controls.jl regular_polys.txt boundary-bases.json`.
- Deletion controls: `FF_NOREMOVE=v1 ... run.jl ... 15`, `FF_NOREMOVE=v5 ... 0`, `FF_NOREMOVE=v1 ... 14`,
  `FF_NOREMOVE=x ... 13`, `FF_IGNORE_OPENING=1 ... 5` (`launch2.sh` launches the other scripts).

The control and classification logs were produced before two cosmetic changes to `run.jl`/`ff.jl` (duplicate places
removed from the list; a generic polynomial-list option added to the gcd routine for `classify2.jl`); the
production logs `small*.log`, `b1*.log` and `classify2.log` were produced with the final code.

## Open

- The exclusion of the q = 0 and m = n = 0 points on bases 1, 8, 10, 11, 14 rests on ChatGPT's one-end results
  [Q: `interior/README.md`, "Fibres over isolated base points"; `interior/end_checks/README.md`, isolated pencil
  bases], which `o14_branch2_a` reran [R] but which were not re-derived here.
