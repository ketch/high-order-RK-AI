# Check: the 19 Newton records zeroX1-13, inf1, inf4-8 of tab:iib-special, second exact computation

Date: 2026-12-14. Method, controls, sheet accounting and reproduction: `NOTES.md`. Labels: [X] exact over a number
field; [Q] quoted. Notation as in NOTES.md (orders per place, in the local parameter of the place).

## Verdict

[X] All 19 records computed exactly with the code base of o14_iib_special_second (independent of round10_b and
qi_B2); all agree with ChatGPT's round-10 records and with the earlier team computations. Every sheet at (0, 5/4)
(132) and at (∞, ∞) (133, of which 52 belong to the kx chart) is accounted for. Each of the 19 records now has two
exact team computations.

## Per record

Orders listed as X E3 n6 D u T c s β Δ. "Ours" = this check [X], log `logs/newton/`; "R10b" =
`cgpt_o14_round10_b/logs/compare.log` [X, read after our results were final]; "qiB2" = `o14_qi_B2/CHECK.md`
[X, read afterwards]; "ChatGPT" = `cgpt/order14-24/bb/round10/checks.log` [Q, data].

| record | places | e | orders (ours) | v(Ξ) | v(Ψ) | our tree path (id) | ChatGPT | R10b | qiB2 |
|---|---:|---:|---|---:|---:|---|---|---|---|
| zeroX1 | 6 | 1 | 0 3 3 0 10 0 0 −1 −1 7 | 26 | 0 | 1/1d1m6 ×6, 1/1d6m1 (1.1.1.1.1.1.1) | same | not computed | same |
| zeroX2 | 6 | 3 | 0 9 9 0 9 3 −1 0 0 3 | 27 | −2 | 1/1d3m6, 2/3d2m1 (3.1) | same | same | — |
| zeroX3 | 9 | 2 | 0 6 6 0 6 2 −1 0 0 2 | 14 | 0 | 1/1d3m6, 1/2d3m1 (2.1) | same | same | — |
| zeroX4 | 12 | 2 | 0 6 6 2 8 2 −1 0 0 2 | 11 | 2 | 1/1d1m24, 1/1d4m6, 1/2d3m1 (4.1.1 or 5.1.1) | same | same | same |
| zeroX5 | 12 | 2 | 0 6 6 2 8 2 −1 0 0 2 | 11 | 2 | 1/1d1m24, 1/1d4m6, 1/2d3m1 (5.1.1 or 4.1.1) | same | not computed | same |
| zeroX6 | 1 | 1 | 0 3 4 1 4 3 −1 0 0 1 | −3 | 0 | 1/1d1m42, 1/1d1m1 (6.1) | same | same | — |
| zeroX7 | 2 | 1 | 0 3 4 1 4 1 −1 0 0 1 | −1 | 0 | 1/1d1m42, 1/1d2m1 (6.2) | same | same | — |
| zeroX8 | 2 | 1 | 0 3 4 2 4 1 −1 0 0 1 | −3 | 0 | 1/1d1m42, 1/1d1m2, 1/1d2m1 (6.3.1) | same | same | — |
| zeroX9 | 4 | 5 | 0 15 20 5 20 5 −3 0 0 5 | 25 | 0 | 1/1d1m42, 1/1d4m5, 2/5d1m1 (6.4.1) | same | same | — |
| zeroX10 | 1 | 1 | 0 3 4 0 3 1 −1 0 0 1 | 2 | 0 | 1/1d1m42, 1/1d1m6, 1/1d1m1 (6.5.1) | same | same | — |
| zeroX11 | 1 | 5 | 0 15 20 0 15 5 −3 0 0 5 | 36 | 0 | 1/1d1m42, 1/1d1m6, 1/5d1m1 (6.5.2) | same | same | — |
| zeroX12 | 2 | 3 | 0 9 11 3 12 2 −2 0 0 3 | 10 | 2 | 1/1d1m42, 2/3d2m1 (6.6) | same | same, but u only ≥ 12 | — |
| zeroX13 | 1 | 5 | 0 15 18 3 20 5 −3 0 0 5 | 25 | 4 | 1/1d1m42, 3/5d1m1 (6.7) | same | same | — |
| inf1 | 1 | 3 | −2 −33 −18 −1 −31 6 −1 0 −1 −7 | −125 | −6 | 2/3d1m1 (4) | same | same | — |
| inf4 | 6 | 6 | −6 −60 −42 0 −54 0 1 0 0 −12 | −213 | 2 | 1/1d1m78, 1/1d6m6, 1/6d1m1 (3.1.1) | same | same, but u only ≥ −56 | — |
| inf5 | 8 | 3 | −3 −27 −21 0 −24 0 1 0 0 −3 | −90 | 2 | 1/1d1m78, 1/1d1m42, 1/1d4m6, 1/3d2m1 (3.2.1.1) | same | same | — |
| inf6 | 3 | 2 | −2 −16 −14 −2 −16 0 1 0 0 0 | −46 | 0 | 1/1d1m78, 1/1d1m42, 1/1d1m18, 1/1d1m6, 1/1d3m2, 1/2d1m1 (3.2.2.1.1.1) | same | same | — |
| inf7 | 2 | 3 | −3 −24 −21 −3 −24 0 2 0 0 0 | −63 | −2 | 1/1d1m78, 1/1d1m42, 1/1d1m18, 1/1d1m6, 2/3d2m1 (3.2.2.2.1) | same | same | — |
| inf8 | 6 | 1 | −1 −8 −7 −1 −1 −1 1 −1 −1 6 | −4 | 0 | 1/1d1m78, 1/1d1m42, 1/1d1m18, 1/1d1m6 ×6, 1/1d6m1 (3.2.2.3.1.1.1.1.1.1) | same | same | — |

Our path notation: m/q = slope (v(y) = m/q), d = degree of the edge factor over the current field, m = multiplicity.
ChatGPT and R10b write d as the absolute field degree of the leaf (e.g. "1/2d9m1" for our "1/2d3m1" over a cubic
field); the paths agree. zeroX4 and zeroX5 are identical records from the two depth-0 roots of multiplicity 24; which
of our two subtrees is called 4 or 5 does not matter. The table rows (places × orders, ℓ, k) agree for all 19
(`logs/table_rows.log`): Σℓ = −1531, Σk = 22 over these records.

## Status after this check

| records | exact team computations before | after |
|---|---|---|
| zeroX2-4, zeroX6-11, zeroX13, inf1, inf5-8 | one (round10_b; zeroX4 also qi_B2) | two (+ this check) |
| zeroX1, zeroX5 | one (qi_B2) | two |
| zeroX12, inf4 | one, with u only a lower bound (round10_b) | two for all entries except u, which has one exact team value (ours) and a consistent lower bound |

Remark for the write-up: the sentence in sec7_iib.tex saying that the 19 records named zeroX1-13, inf1 and inf4-8
have one exact computation can now say two (FINDINGS 240, 246 and this check), with the u entries of zeroX12 and inf4
exact in this check only.

## Problems found

None. No disagreement in any entry.
