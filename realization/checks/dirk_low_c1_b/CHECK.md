# Check B of `realization/dirk/low_c1/NOTES.md` (independent recomputation)

2026-12-12. Checker B, own code only (nothing imported from the author's folder). Labels: [X] exact, [M] modulo a
prime, [N] numerical, [Q] quoted. All workstation jobs have finished.

## 1. Stored methods (order check at 120 digits, all rooted trees through order p+1)

Own code: `trees_b.py` (trees as multisets of children; counts 1,1,2,4,9,20,48,115,286,719 and the identity
sum alpha(t) = (n-1)! checked for n <= 10), `order_check_b.py` (mpmath, 120 digits, residual b.Phi(t) - 1/gamma(t)).
Log: `logs/order_checks.log`.

| file | max residual, orders <= p | max gamma*b.Phi-1 at order p+1 | zero rows | nodes 0 | b_1 | a_ss | c_s | b_s |
|---|---|---|---|---|---|---|---|---|
| s4_p5_a11_3over10 | 5.0e-51 | 0.193 | none | none | 0 | 0 | 1 (to 1e-50) | 1/9 (20 digits) |
| s7_p7_a11_1over4 | 6.0e-61 | 0.179 | none | none | 0 | 0 | 1 (to 7e-61) | 1/16 |
| s4_p5_control_c1zero | 7.3e-51 | 0.207 | row 1 | c_1 | 0.1188 | 0.1991 | 0.8009 | 0.6666 |
| s7_p7_control_c1zero | 1.1e-59 | 0.238 | row 1 | c_1 | 0.0499 | 0.3010 | 0.6990 | 0.8985 |
| s8_p8_control_c1zero | 5.8e-41 | 0.256 | row 1 | c_1 | -0.0590 | 0 | 1 | 0.0380 |
| s10_p9_control_c1zero | 1.4e-30 | 0.279 | row 1 | c_1 | 0.0404 | 0 | 1 | -0.0120 |

All six: order p holds and order p+1 fails [N]. Negative controls: perturbing b_1 or a_21 by 1e-20 raises the
order <= p residual to 1e-23 .. 1e-20 in every case (detected). Nodes of the c_1 != 0 methods: p = 5: (0.3, 0.155051,
0.644949, 1) (Radau IIA nodes (4 -+ sqrt 6)/10 and 1 for the weighted stages); p = 7: (0.25, 0.105592, 0.586491,
0.424395, 0.0340508, 0.786022, 1); min |c_i| = 0.155 and 0.034. Zero diagonal entries: only a_ss in the two c_1 != 0
methods; stages 1 and s in the p = 8, 9 controls. All agree with NOTES.md Section 2 (the order p+1 values agree with the
author's 1.9e-1, 1.8e-1, 0.26, 0.28).

## 2. p = 6, s = 5 with t a_11 = 1 (msolve, new primes 65519 and 1000000007)

Own generator `make_ms_b.py` (sympy expansion, written term by term, coefficients reduced to [0, prime), asserts no
parenthesis). Sanity check: the generated p = 5, s = 4 equations vanish to 7e-50 at the stored a_11 = 3/10 method
(`logs/sys_sanity.log`). msolve current source (workstation `~/rk_msolve/inst`, commit f5216f9), `-g 2 -t 1`, one core,
systemd-run MemoryMax=16G. Log `logs/ms_run.log`, bases `ms/*.gb`.

- p = 6, s = 5, 37 order conditions + t a_11 - 1 (21 unknowns, 38 equations): reduced basis [1] modulo 65519 and modulo
  1000000007 [M]; 3-4 s each, peak resident memory 100 MB. **Confirms** "every 5-stage DIRK of order 6 has a_11 = 0"
  modulo two further primes.
- Positive control: p = 5, s = 4 with t a_11 - 1: 33-element basis (not [1]) modulo both primes [M].
- Extra control p = 6, s = 5 without t (a_11 free; methods with a_11 = 0 exist): **inconclusive**; msolve did not
  finish within the 1800 s cap for either prime (exit 124; about 0.9 GB resident after 3 min; peak not recorded because
  the run was stopped by `timeout`). The positive control that was asked for (p = 5, s = 4 with t a_11 = 1) is
  nonempty, so the pipeline does return non-{1} bases; the p = 6 [M] result rests on that control.

## 3. p = 5, s = 4: forced structure (msolve, same primes)

With t a_11 - 1 added, each of u b_1 - 1, v a_44 - 1, v (c_4 - 1) - 1 gives [1] modulo 65519 and 1000000007 [M].
Control: u b_2 - 1 instead gives a 33-element basis (nonempty) [M]. Also t a_11 - 1 with c_2 c_3 = 0 gives [1] [M]
(agrees with the author). Additional finding: c_2 c_3 = 0 alone (a_11 free) also gives [1] modulo both primes [M],
so every 4-stage order-5 DIRK has c_2 != 0 and c_3 != 0, whatever a_11 is (the author's statement is a special case).
Peak memory 8-23 MB. **Confirms** b_1 = 0, a_44 = 0, c_4 = 1 when a_11 != 0 (modulo two further primes; together
with the author's three primes, five primes; still not certified over Q).

Numerical side remark [N]: a 1-second laptop run of my search at p = 5, s = 4, a_11 = 0.3 gave 10/40 successes, all
with b_1 ~ 1e-14, c_4 = 1, b_4 = 1/9, a_44 of size 1e-8..1e-7 (singular solution; entries of size sqrt(residual)).

## 4. p = 8, s = 8 search (own numba forward-mode Jacobian + MINPACK LM via scipy)

`search_b.py` (Jacobian checked against central differences: rel. error 4e-11), `run_search_b.sh`, `classify_b.py`.
Starts: c_i ~ U(0,1), a_ii ~ U(0,0.4), off-diagonal ~ N(0,0.3), a_i1 set to match c_i, b ~ U(0,1) normalized.
Success: ||r||_2 < 1e-10 and max|x| < 1e3. Jobs (40 min each, one core each): a_11 = 0.3 on two cores (seeds 101, 102),
control a_11 = 0 on one core (seed 201).

Results [N] (logs `runs/*.log`, solutions `runs/*.sol`, classification `logs/classify_p8.log`):

| a_11 | starts | successes | rate | best ||r||_2 |
|---|---|---|---|---|
| 0.3 (seeds 101, 102) | 2996 | 0 | 0 | 1.5e-5 |
| 0 (control, seed 201) | 1471 | 69 | 4.7% | 1.5e-14 |

At the control's rate about 140 successes would be expected in 2996 starts if methods with a_11 = 0.3 were as easy to
reach; none were found, and no a_11 = 0.3 run came below ||r||_2 = 1e-6. All 69 control solutions have a zero first row
and an explicit last stage at node 1 (a_88 = 0, c_8 = 1): 67 to 1e-5, and 2 with a_88 = 1.2e-5 and 1.3e-5 and
c_8 = 1 - a_88 (singular solutions in double precision; the matrix [A; C - I] has a singular value of the same size,
i.e. an origin column within that accuracy). This agrees with NOTES.md (type (O, O) at p = 8; 0 of about 8,400
author starts with a_11 != 0) [N]. The two best a_11 = 0.3 points are degenerate: in one, b_1 = b_2 = b_4 = 0 to
3 digits (stage 1 unused); in the other, rows 2-5 are nearly zero (max entries 1e-3 .. 2e-2) with max|x| = 827.
My best residuals (1e-5) are worse than the author's (4e-10); my start distribution differs from the author's.

## 5. Jobs

All finished (msolve batch 02:58:58, searches about 02:42 workstation time); PIDs were recorded in the workstation
folder `rk_dirk_lowc1_chkB/pids.txt`; nothing was stopped by hand. Cores 14, 15, 33, 34 are free.

## 6. Verdict

1. Stored methods: **confirmed** [N].
2. p = 6, s = 5 has no method with a_11 != 0: **confirmed modulo two new primes** [M] (65519, 1000000007).
3. p = 5, s = 4 with a_11 != 0 forces b_1 = 0, a_44 = 0, c_4 = 1: **confirmed modulo two new primes** [M].
4. p = 8, s = 8: **consistent**: 0/2996 at a_11 = 0.3 vs 69/1471 at a_11 = 0 [N].

Corrections: none required. Suggested additions: (i) the [M] statements at p = 5, 6 also hold modulo 65519 and
1000000007; (ii) at p = 5, s = 4, c_2 c_3 != 0 holds for every method, not only when a_11 != 0 [M].
Not certified over Q (Section 4 of NOTES.md still applies).

## Reproduce

`python3 trees_b.py`; `python3 order_check_b.py FILE s p`; `python3 make_ms_b.py s p prime OUT [inv11 invb1 invb2
invass invcs1 c2c3]` then `run_ms_b.sh CORE` on the workstation (msolve `-g 2 -t 1`); `run_search_b.sh CORE A11 SEED
TLIMIT NSTART TAG` (calls `search_b.py 8 8 ...`); `python3 classify_b.py 8 runs/*.sol`.
