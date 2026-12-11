# Order 12 needs 19 stages, and better bounds from order 14 on

**Update (2026-12-07):** order 13 needs at least 21 stages: `../order13/PROOF.md`. The table below is updated accordingly.

**Superseded (2026-12-07):** `../growth/PROOF.md` proves all bounds below, and better ones from order 13 on, with one lemma.

Date: 2026-12-07. Proofs by hand, not peer reviewed, not formalized in Lean. Only the caterpillar conditions are used (the order conditions for y' = M(t)y), over any field of characteristic 0.

Notation (as in `writeup/proof/short_proofs.tex`): n is the number of stages; F_k and Fh_k are the column and row defects of words of length <= k; h = bA - b(I-C), so h = 0 is D(1); an *end column* is e != 0 with Ae = 0, Ce = e.

## Results

1. **Order 12 needs at least 19 stages.** If n = 18, then h = 0 (item 2), and n = 18 with h = 0 is impossible (`PROOF_H0.md`).
2. If p >= 9 and h != 0, then dim Fh_5 >= 6 (`NOTES.md`, Section 2, with its step (iv) written out in `../checks/order12/CHECK_ORDER12.md`, Section 4).
3. If p >= 10 and n is minimal, then dim F_7 >= 8 (`PROOF_H0.md`, Section 6).
4. If p >= 9, h != 0 and there is no end column, then dim Fh_6 >= 8 (Lemma E in `../checks/order12_h0/CHECK_H0.md`, Section 6).
5. **Bounds for p >= 14:** n >= 22 at order 14, and n >= ceil(3p/2) + 2 for p >= 15 (case by case in CHECK_H0.md, Section 6).

| order p | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| ceil(3p/2), the previous bound here | 18 | 20 | 21 | 23 | 24 | 26 | 27 | 29 | 30 |
| **new bound** | **19** | **21** | **22** | **25** | **26** | **28** | **29** | **31** | **32** |
| new bound without item 4 | 19 | 20 | 22 | 24 | 26 | 27 | 29 | 30 | 32 |
| Zhang, characteristic 0 | 18 | 20 | 21 | 23 | 25 | 27 | 28 | 30 | 31 |
| Zhang, ordered fields | 19 | 20 | 21 | 23 | 26 | 27 | 29 | 30 | 32 |

The last two rows are the statements of `ai-generated/lower-bounds/README.md` in D. K. Zhang's repository `dzhang314/RKResearch` (revision 142293ce; AI-generated, not peer reviewed; not checked here). They use the conditions for all rooted trees.

## Who checked what

| Item | Derived by | Checked by |
|---|---|---|
| n = 18, h = 0 is impossible; item 3 | prover | supervisor; independent checker (`../checks/order12_h0/`) |
| item 2 and its corollary | supervisor | independent checker (`../checks/order12/`) |
| item 4 (Lemma E) | the checker of `PROOF_H0.md` | supervisor, by hand; the prover of order 13; and a separate checker, with a complete proof in `../checks/short_proofs_12/CHECK.md`. The bounds at odd orders p >= 13 depend on it. |

## Open

(Update 2026-12-11: all three are answered. Order 14 needs at least 24 stages (FINDINGS 49), so 24 or 25 (FINDINGS 74). 19 stages suffice at order 12, for linear problems (FINDINGS 63) and for all rooted trees (FINDINGS 67). dim F_k - k is unbounded, since dim F_k >= (k-2)^{3/2}/3 - 3k/4 (FINDINGS 50, `../superlinear/PROOF.md`, Corollary 2).)

- Order 14 with 22 stages: the count again forces h = 0 and dim F_6 = dim Fh_6 = 6, but the argument of order 13 gives only one equation there instead of three (`../checks/order13/CHECK.md`).
- Whether 19 stages suffice for the caterpillar conditions at order 12. Zhang states a 20-stage method of order 12.
- Whether dim F_k - k is unbounded. If it is, the method gives more than 3p/2 + constant.
