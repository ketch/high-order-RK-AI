# Check: exact 19-stage methods of order 12 (no interval arithmetic)

Date: 2026-12-17. Checker: the realization supervisor. Labels: [X] exact computation, [M] modulo a prime,
[N] numerical, [Q] quoted. No code from `cgpt/` was run or imported; the scripts here are my own. Not peer reviewed.

Three results are checked here:

1. **ChatGPT, round 1** (`cgpt/order12-exact/`): an exact description of the archived method
   `search/solutions/s19_p12_realization_smallcoef.txt`, as a straight-line arithmetic circuit in three algebraic
   numbers d = 1 - c16, z = c9 and h = 1 - c14. The proof of order still used the Krawczyk boxes.
2. **ChatGPT, round 2** (`cgpt/order12-exact-2/`), answering
   `realization/prompts/chatgpt_2026-12-17_order12_no_intervals.md`:
   - explicit monic relations of degrees 12, 2 and 8 for d, z and h (field degree 192);
   - a proof of order 12 without interval arithmetic. It shows the 131 nonvanishing conditions of the order-12
     argument by nonzero residues modulo 100019, and selects the real root by exact sign tests.
3. **The order-12 agent** (`realization/one_more/order12_exact/`): a different method, with c11 = 1/10,
   h6 = 39/50 and c2 = 1/4, on the same branch c8 = c3 = c4/2. Its field has degree 96 (degree 12, then three
   quadratic extensions). All 7813 conditions were evaluated exactly in that field.

## 1. ChatGPT round 1: the circuit

| Check | Script | Result |
|---|---|---|
| Evaluate the circuit at 140 digits, with roots chosen in the file's intervals; compare with the archived method | `evalc.py` | all 190 entries agree to 5.0e-111; max abs a_ij = 4.18 [N] (`logs/evalc.log`) |
| Evaluate the circuit over F_p; find all (d, z, h) with P = quadratic = tail = 0 (divisions checked only in the registers each output depends on) | `modp.py` | 16 points at p = 100019 and 4 at p = 100043 (`logs/modp_*.log`) |
| spancheck at those 20 points | spancheck, prime argument | all conditions through order 12 hold at every point; every point first fails at order 13, at tree [[[*]],[[*]],[[*]],[[*]]]; control a_17,3 += 1 fails at order 2 [M] (`logs/spancheck_circuit_modp.log`) |
| Degree of `tail` in h, by rational reconstruction from 600 values, p = 100019, (d, z) = (23224, 3089) | `degh.py` | numerator degree 8, denominator degree 8 [M] (`logs/degh.log`) |

## 2. ChatGPT round 2: explicit tower of degree 192

| Check | Script | Result |
|---|---|---|
| The three relations of `relations.txt` (parsed with SymPy) | `relcheck.py` | monic, of degrees 12, 2, 8; the relation for h does not involve z [X] |
| Relations at the circuit's real point (d, z, h from `evalc.py`, 135 digits) | `relcheck.py` | all three vanish: 5.5e-142, 2.1e-133, 6.1e-134 [N] |
| Relations at three of my F_p points (section 1) | `relcheck.py` | all zero [X] |
| P irreducible over Q | SymPy | yes [X] |
| Field degree 192 | `relcheck.py` | At p = 101 and p = 1009, d = 12 and d = 852 are simple roots of P. At p = 101 the quadratic is z^2 + 13z + 45, irreducible mod 101. At p = 1009 its roots z = 619 and z = 636 are simple, and at both the octic in h is irreducible mod 1009 (one factor of degree 8). [X] |

By Hensel lifting, d and z embed in Q_p. A monic p-integral polynomial whose reduction is irreducible is then
irreducible over Q_p, and so over the subfield. Hence [Q(d, z, h) : Q] = 12 * 2 * 8 = 192, as ChatGPT states.
I did not check separately that every coefficient is p-integral at these places. Evaluating the coefficients
modulo p met no zero denominator.

**Not checked by me** (ChatGPT's claims, `cgpt/order12-exact-2/README.md`):
- the proof of the rational-function identity tail = N(w)/D(w), by degree bounds and 121 exact sample points;
- the list of the 131 nonzero residues and the 5x5 minor, together with their correspondence to the hypotheses of
  `realization/checks/one_more_order12_nonlinear/CHECK.md` and `realization/one_more/order12_opt/NOTES.md`,
  Section 6;
- the lower bound "field degree divisible by 24 on the component with c8 = c3 and free c11";
- the two searches for smaller fields modulo primes.

The principle of the nonvanishing argument is correct. If an element of the number field is a polynomial
expression whose divisions are all units at a prime of residue degree 1, and its image there is nonzero, then the
element is nonzero.

## 3. The agent's degree-96 method

| Check | By | Result |
|---|---|---|
| All 7813 trees through order 12, exactly in K96 (`exact_alltrees.py`, 10 shards, 31 min) | agent | every residual 0 [X]. I read the code: Phi(t) = product over the children s of A Phi(s), gamma = order times the product of the children's gammas; it asserts the tree count of 7813. Equality is decided by the flint/quadratic-extension classes of `fields.py`, which compare coefficient vectors. |
| 3 trees of order 13, exactly | agent | nonzero [X] (so the equality test is not vacuous) |
| spancheck on the 52 MB tower file at the agent's prime 1000000271 | agent | order 12 holds and order 13 fails at all 4 points [M] |
| spancheck on the same file at three other primes | me (`logs/run.log`, `logs/o1[23]_*.log`) | p = 1000000349 (4 points), 1000000411 (8), 1000000433 (4): order 12 holds and order 13 fails at every point. Seven other primes have no point (spancheck exit 2, "the tower has no point"). [M] |
| Control: a_17,3 += 1, p = 1000000349 | me (`logs/ctrl_perturb_1000000349.log`) | fails at order 2 at all 4 points [M] |
| All rooted trees through order 13 at real point 14 (the agent's 130-digit decimals `methods/s19_p12_c8half_real_14.txt`) | me (`alltrees_num.py`) | orders 1-12 (7813 trees): largest residual 2.4e-129; order 13: 4.4e-7 [N] (`logs/alltrees_num_pt14.log`) |
| Choice of the real points (`realsign.py`) | read by me | Sturm isolation of the 4 real roots of h12 by exact bisection. Signs of elements of K12 come from Sylvester's theorem, V(lo) - V(hi) for the sequence (h12, h12' g). The sign of z0 + z1 sqrt(disc) is taken from the signs of z0, z1 and z0^2 - z1^2 disc. Only rational arithmetic is used. The 20 real points found match the numerical count. |
| Exact spancheck at P = 12 | agent | stopped after 71 min (building the 96-dimensional tower algebra from coefficients of thousands of digits); not repeated |

## Verdict

- **The agent's method:** an explicit real 19-stage method of classical order exactly 12, over a field of degree 96.
  The exact proof is the agent's evaluation of all 7813 trees in K96 [X], with the real point selected by exact
  sign tests. That evaluation has been run by one program only. My code review, spancheck modulo four primes
  (20 points in all, with a control) and the 130-digit residuals of all trees support it. No interval arithmetic
  is used.
- **ChatGPT round 1** describes the archived small-coefficient method exactly [X/M/N, section 1].
- **ChatGPT round 2:** the tower of degree 192 is correct [X]. Its proof without interval arithmetic is plausible,
  but only the parts in section 2 are checked.
- For Lean, both fields are large: coefficient heights of about 1,300 to 4,400 digits, and exact tableau files of
  52 MB (agent) or about 70 MB (ChatGPT's estimate).

## Files

`evalc.py`, `modp.py`, `degh.py`, `relcheck.py`, `alltrees_num.py`, and `logs/`. Run them from this folder.
- `evalc.py CIRCUIT ARCHIVE OUT [POINT]` (mpmath)
- `modp.py CIRCUIT p OUTDIR` (numpy)
- `degh.py CIRCUIT p d z N`
- `relcheck.py RELATIONS POINT` (SymPy)
- `alltrees_num.py TABLEAU P`

The 52 MB exact file of the agent's method is not in the repository. `realization/one_more/order12_exact/build_exact.py`
regenerates it in about 34 minutes.
