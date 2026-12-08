# Independent check of the two-kill reduction of (9,12) (2026-12-03)

Report of the independent proof-checker agent, saved by the manager. It checked
`analysis/lower_bound/NOTES.md` as committed in 061be13 (the later working copy was only skimmed; it
already adopts the corrections below). Notation as in NOTES.md: Sp$_n$(p,s) is Butcher's spine system
with weight $(1-t)^n/n!$; G($\omega$;p,s) the same with weight $\omega$; $\mathcal W_d$ the nonzero
polynomials of degree $\le d$; chart cK = the part of $\mathcal W_3$ with $r$ monic of degree K.

## Verdict

No error found in the reduction. Given (A) [Sp$_1$(8,11) forces $c_{11}=1$; not yet reduced to finished
computations], "G(r; 6,6) = ∅ for every nonzero cubic r" [charts c0-c2 empty modulo three primes; c3
open], and the cited Butcher results (1965 Lemma 13; the 1985 theorem for n = 0, 1), Sp(9,12) is empty,
and that rules out 12-stage order-9 methods. The main problem is computational: msolve's
"characteristic 0" emptiness is a single-prime result; so far only the (5,5) systems are confirmed
exactly over $\mathbb Q$ (Singular).

## 1. Lemmas (Sections 2-4)

- Lemma 0, Lemma 1, Corollary 3, Lemma 4(a), Lemma 4(b), Corollary 5, the (9,12) assembly: [verified].
- Lemma 2 [verified]; wording: "exactly one of" is false ((i) and (ii-a) can both hold, e.g. D(1)$_n$
  with $c_{s-1}=c_s$), but the split actually used is exhaustive. Fact B (positivity, $p\ge4$) is
  correct and works for complex methods. Fixed in the working copy.
- Lemma 4(a): for $d=0$ the root is undefined but the conclusion $\omega\propto1$ holds.
- Lemma 4(b) is stronger than stated: $d+1\le p-3$ is not needed (part (a) gives $r\ne0$ for every
  nonzero $(x,y,z)$). This also explains why G(monic quartic; 5,4) is nonempty: some quartics are
  orthogonal to $t\,P_3$, so $u=0$ solves it for every A (degenerate).
- Corollary 5 [gap, fixed]: needs $s-2(k-1)\ge3$; holds in the application (12 → 10 → 8 → 6).
- All data in the reduction can be taken real, so the Butcher results are needed only for real data.
- Assembly: Lemma 1 maps Sp$_0$(9,12) to Sp$_1$(8,11); (A) gives $c_{11}=1$; Corollaries 3 and 5 give
  $c_{12}=1$ or a point of G($\mathcal W_3$;6,6), with stops Sp$_{0,1}$(8,10) (1985) and Sp$_{0,1,2}$(7,8)
  (1965 Lemma 13); $b_{12}=0$ leads to Sp$_0$(9,11), then Sp$_1$(8,10) = ∅; with $c_{11}=c_{12}=1$ the
  weights $(1-c)b$ vanish at stages 11, 12, giving a point of Sp$_1$(8,10) = ∅.
- Plan for (A) [verified as a reduction, not proved]: the β, γ and generic sub-branches are exhaustive;
  $E_\beta$, $E_\gamma$ derived correctly; the committed A79_beta, A79_gamma, gfa_6_7 inputs encode them.
- Sp(9,12) = ∅ implies no method [verified]: spine conditions are a subset of the order conditions.

## 2. Butcher citations (checked in the PDFs)

- 1965 [verified]: Lemma 2 (p. 411), 3 (p. 412), 4 (p. 413), 6 (p. 414), 12 (p. 415), 13 (p. 416, for
  $S_n$ with any n). The proofs of Lemmas 5 and 8-13 pair a left word of b with a right word of c
  every time (every U and V matrix checked); they never use $\sum b=1/(n+1)!$; Lemma 5 preserves every
  elementary weight. So they hold for the spine systems.
- 1985 [verified as a citation]: p. 522, eq. (1.3), $m\le8$, $z_i=i$ for C; the author states only
  (1.3) is used; the checker's generator reproduces (1.3) for n = 1. [unclear] The 20-page proof itself
  was not re-checked.

## 3. Computations

- Own generator (`gencheck.py`, variables $a_{ij}$ with $j\ge1$ and $u_i$): after a linear change of
  variables, identical term by term to the analyzer's systems (ga_5_5, ga1_5_5, gw3_6_6_c0-c3, ga_6_6,
  ga1_6_6, sp3_6_6, gw4_5_4_c4); ga2/ga3w checked by hand. No committed .ms file has parentheses.
- [gap, important] msolve 0.11 `-g 2` char 0 is single-prime (`lifting-gb.c`,
  `gb_modular_trace_learning`; verbose log confirms). [verified] The parenthesis bug is real.
- msolve at three primes (new random, 1073741827, 2147483629): [1] for ga_5_5, ga1_5_5, ga2_5_5, ga3_5_5,
  gw1_5_5_c0, gw1_5_5_c1 (0.2 s); sp1_6_6, sp2_6_6, sp3_6_6, gw3_6_6_c0 (6 s); gw3_6_6_c1, ga_6_6,
  ga1_6_6 (8 s); gw3_6_6_c2 (15 s, 0.49 GB). Control gw4_5_4_c4 not [1].
- **Singular (slimgb, exact over $\mathbb Q$): unit ideal** for gw1_5_5_c0 (0.9 s), ga_5_5 (15 s),
  gw1_5_5_c1 (16 s), ga1_5_5 (23 s), ga2_5_5 (30 s), ga3_5_5 (34 s). Control gw4_5_4_c4: not unit, 347
  elements, dimension 6 (matches msolve). gw3_6_6_c0 in $a_{ij}$ variables: timed out at 1 h (4.6 GB).
  So the (5,5) results behind F(n,6,7) are confirmed by two programs, one exact.
- Numerical least squares: 0 of 40 starts converge on ga_5_5, ga1_5_5, gw1_5_5_c1 (best 4-5e-7); 0/12
  on ga_6_6; controls converge.
- Chart c3: the analyzer's run crashed at 15.8 GB (likely the `ulimit -v` cap); rerun mod p under a 32 GB
  systemd scope (PID 2724656, CPU 2, 8 h timeout) was at 14.4 GB after 64 min, past where earlier runs died.

Jobs left running (16 GB scopes, Singular 3 h timeout): msolve c3 mod p (CPU 2), Singular gw3_6_6_c1
(CPU 4), c2 (5), ga_6_6 (7), c0 and c2 in $c_i$ variables (6, 1). Logs in `~/rk_proofcheck/ms/` and
`~/rk_proofcheck/singrun/`.

## 4. Gaps and suggested fixes

1. Certify the load-bearing charts gw3_6_6_c0-c3 over $\mathbb Q$ (Singular running; Nullstellensatz
   certificate if too slow).
2. Chart c3: let the 32 GB run finish; else more memory or a split (e.g. $c_2=0$ vs $c_2\ne0$).
3. (A) is open.
4. Butcher 1985's proof was not re-checked.
