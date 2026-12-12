# Check B of `cgpt/exact33-34/` (exact tableaux near the archived 122-stage order-33 and 131-stage order-34 methods), 2026-12-12

Checker B: independent numerics on the stored decimals. Another checker works separately. Labels: [X] exact computation on
the decimal strings, [N] numerical, [I] ball arithmetic, [Q] quoted, [H] heuristic. Numbers, programs, reproduction: `NOTES.md`.
No code in `cgpt/` was run or imported.

## Verdicts

| file (`search/solutions/`) | stages, explicit | order 1..p on the decimals | order p+1 | vs archive (scaled max diff) | verdict |
|---|---|---|---|---|---|
| s122_p33_exactA33t_1.txt | 122, strictly lower triangular [X] | pass; max d 1.8e-92 (own), 3.0e-110 (forest), 1.1e-98 (series) | fails; bush 4.654657921600e-13 | 6.8e-84 < 1e-83 [X]; same stages, same support above 1e-40 | **order exactly 33 [N]; consistent with the README** |
| s122_p33_exactA33t_2.txt | 122, same | pass; 1.4e-92, 3.9e-110, 9.2e-99 | fails; 4.624916135183e-13 | 1.9e-84 < 1e-83 | **order exactly 33 [N]** |
| s122_p33_exactA33u_1.txt | 122, same | pass; 3.6e-92, 6.7e-111, 6.7e-99 | fails; -1.027496343950e-13 | 1.3e-85 < 1e-84 | **order exactly 33 [N]** |
| s131_p34_exactB34a_1.txt | 131, same | pass; 2.0e-94, 1.5e-115, 1.9e-103 | fails; 1.433856717177e-16 | 1.9e-66 < 1e-65 | **order exactly 34 [N]** |
| s131_p34_exactB34a_59.txt | 131, same | pass; 4.3e-88, 1.5e-113, 2.6e-97 | fails; -9.138832616181e-16 | 1.9e-66 < 1e-65 | **order exactly 34 [N]** |

"Pass" = (a) own program (`own_trees.jl`, Arb, 1000 bits; every defect enclosed for the decimals [I]): all 141,083 trees
through order 15 (max 6.1e-120 .. 2.2e-118) and 200 random trees plus bush and tall tree at every order 1..p+1;
(b) `forest_random.py` (new seed 31337, 200 digits); (c) `series_test_own.py` at 200 digits on systems 4-6. At p+1 every
tested tree fails (own min abs d 1.1e-17 .. 7.8e-15), forest gives 1e-13 .. 1e-9, series relative errors 3 .. 81.
The bush values agree with the README's "normalized next bush" to all 9 printed digits [N].

- Stated error bound as balls [I, given the stated bounds Q]: with every listed entry x widened to x +/- E max(1,|x|),
  E = 1e-133 / 1e-133 / 1e-132 / 1e-149 / 1e-149, all 202 tested order-(p+1) trees per file stay bounded away from zero
  (min abs d >= 1.2e-16). If the stated bounds hold, the exact tableaux do not have order p+1.
- Distinct members [X]: a_21 = 0.101391375492, 0.101394470242, 0.102836433359, 0.480572317919, 0.478796895535 (README's
  values to its 10 digits); smallest pairwise difference 3.1e-6.
- New vs archived defects [N, I]: largest normalized defect through order p falls from 3e-53 .. 1e-51 to about 2e-92 (order 33)
  and from 7e-27 / 2e-21 to 2e-94 / 4e-88 (order 34); in the forest scaling from 1e-70 to 1e-110 (order 33) and from
  3e-49 / 1.5e-45 to 1.5e-115 / 1.5e-113 (order 34); series from 1e-58 to 1e-98 and from 2e-36 / 9e-31 to 2e-103 / 3e-97.
- sum(b) - 1 on the decimals [X]: archive 1.3e-86 .. 6.7e-86 (nonzero, as the README says), new 7e-145 .. 8e-139.
- Negative control: one order-one entry + 1e-60 raises the largest defect through order p to 5e-27 .. 4e-30 (own, already
  at order 2), 1e-52 .. 5e-46 (forest), 1e-38 .. 7e-33 (series). Positive controls: RK4, and the archived tableaux.

What this check does not cover: ChatGPT's existence proofs (inclusions, predictor/correction construction, Theorem E). It
shows that the stored 150-digit decimals satisfy all tested order conditions through order p to about 1e-88 or better,
fail order p+1 by at least 1e-17, lie within the stated distance of the archived methods, and are five distinct members.

## Corrections and remarks (numbered)

1. **Tiny nonzero entries in the exports.** Each new file prints nonzero entries that are probably exact zeros printed from
   enclosures [H]: a entries 108, 116, 110 (order 33; abs <= 2.0e-173) and 4, 4 (order 34; abs <= 1.2e-286); b entries 46
   (order 33, stages 15-61 except 40; abs <= 6.9e-256) and 50 (order 34, stages 14 and 20-69 except 48; abs <= 5.7e-251).
   They lie inside the stated error bound of zero and change nothing about the order; no stage becomes unused when they are
   set to zero. The export should print them as 0, or the header should say that entries below the error bound may be zero.
2. **"Same zero pattern" holds only above a threshold.** The archived files have 30-32 (order 33) and about 1000 (order 34)
   small nonzero entries (abs <= 3.3e-90, resp. <= 1.3e-72) at positions that are exact zeros in the new exports, and the
   archive omits zero entries that the new files list. The positions with abs >= 1e-40 are identical (6364 at order 33, 7279
   at order 34), with no sign change, and the stage order is the same (nodes agree to 1e-47 or better). The README does not
   claim more; this is a precision for anyone citing "same tableau up to 1e-83".
3. The README's bound "error vs archive < 1e-83" for A33t_1 is nearly attained by the decimals themselves (6.8e-84 at a(99,69));
   consistent, but there is less than one digit of margin. For the order-34 pair the largest scaled difference, 1.87e-66,
   is at the same entry a(61,22) in both files (a coefficient of the shared predictor k17T1) [X].
4. The "1e-45..1e-49" archived order-34 defects are in `forest_random.py`'s scaling (largest term); in the plain normalized
   defect d(t) = gamma b.Phi - 1 the archived B34a_1 and B34a_59 reach 6.6e-27 and 2.2e-21 (large coefficients, up to 2e30).
   Both scalings are reported above.
5. The B34a_59 export has defects up to about 1e6 times larger than B34a_1 (own 4.3e-88 vs 2.0e-94, series 2.6e-97 vs
   1.9e-103); still more than 70 orders of magnitude below the order-(p+1) margin.

No statement of the README that this check covers (stage counts, explicitness, distance to the archive, distinct members by
a_21, nonzero rational residual of sum b in the archive, order p, failure at p+1, the normalized next bush values) was found
to be wrong.
