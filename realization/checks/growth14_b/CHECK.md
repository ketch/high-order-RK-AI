# Check B of `realization/growth14/NOTES.md`

Date: 2026-12-11. Independent checker B (one AI agent). Not peer reviewed.
Labels as in the notes: [P] proved by hand, [X] exact, [M] modulo primes, [H] hypothesis.
[G10] = `../../growth10/NOTES.md`, NOTES = `../../growth14/NOTES.md`, [CKB] = `../relaxed_games_b/CHECK.md`.
I rederived the model of NOTES 3.1 from [G10] (Section 1 and Lemma 5) before reading NOTES Section 3. I wrote my own
programs for the gains and for the closure. I read the author's `closure.py` only afterwards, to compare how b is defined.
Computations ran on the workstation (two cores, one single-threaded process each, memory cap 8 GB, peak RSS about
110 MB) and, for runs under a minute, on the laptop.

## Verdict

**Holds with corrections.** Every number of Section 1 that I recomputed agrees, including all of `logs/h1_bounds.log`.
The reduction of Section 3.1 is correct as a relaxation. The computations of 3.2 reproduce with my own code, including the
three single-prime artifacts. A search over wider families of spaces W (about 154,000 spaces, counted over three runs) found no killable space
with x > 2 kappa. None of the corrections changes a number of the notes.

**Corrections**

1. **Caution about H1 (Section 2, note added).** The facts are quoted correctly from [CKB] Section 4 and FINDINGS 182. The
   conclusion "Whether this affects H1 for tableaux is open" is misleading. All the violations found there have kappa = 1,
   where H1 is [G10] Lemma 5. That lemma is proved and has been checked twice, under the hypotheses of H1 (F_(k+2)
   exhausted, 2(k+1) <= p, minimal tableau). So for tableaux, those states cannot be killed. The violations show only that
   the free-reuse game lacks constraints that tableaux satisfy. Already the model of 3.1 kills nothing with x > 2 at b = 2
   (NOTES 3.2 control; my Section 3). The violations give no evidence about kappa = 2, 3. Suggested wording: "These
   violations have kappa = 1, where H1 holds for tableaux by [G10] Lemma 5; so the free-reuse game is weaker than the model
   of 3.1, and its failures say nothing about H1 for kappa >= 2."
2. **Model 3.1 omits relations that hold, and two of the three "sharp" examples are not states of tableaux (Section 3)**
   [P, M]. The derivation of 3.1 also gives, for every u, v, z in W1 with Ju + tv = z,
   g_i(u) + c_i f_i(v) = f_i(z) ("model+", Section 2 below). (a), (b) and (c) are special cases. In model+, no W with
   W1 = V_(k+1) and k >= 2 can be killed [P]. The examples k = 6 (chains (3,2,0), (7,2,0)) and k = 9 ((3,2,0), (7,2,0),
   (11,2,0)) have W1 = Q_1(W) = V_(k+1), so they are killable only in the relaxation. The example k = 8 ((3,2,1), (7,2,1))
   stays killable in model+, and so does k = 12, (3,2,1), (7,2,1), (11,2,1), which has b = 4, x = 6 [M, mod 43, 59, 101].
   So "x = 2 kappa is attained" still holds in the stronger model for b = 3 and 4. However, the notes should cite the k = 8
   and k = 12 examples, not the k = 6 and k = 9 ones. A proof of H1 (Section 4 of the notes) may use model+.
3. **Minor (3.2, structure of the closure).** "Level 3 = kappa more, available at every node c": in my runs the third
   round is reached at every node except 0 and the chain nodes. For example, mod 43 the k = 6 example gets 40 of the 43
   nodes, and the missing ones are 0, 3, 7. Those nodes give nothing new in that round.
4. **Minor (Section 1, provenance).** The value N(2,4) = 17 for rows(2,4) <= 15 is in no log of `growth14/logs`. Only
   r24_13 and r24_11 were logged. I recomputed it, and it is correct: N(2,4) = 17, no order improved (`logs/gains_own.log`).

## 1. Gains (Section 1) [X]

`mygains.py` takes the event model of `growth13/count13.py` as the definition: the same events and the same rules L1-L4,
(a), (b), last, m2, m3, l45, fxi and abr. The minimization is my own. It is a forward search over pairs (state, budget),
where the budget is the least remaining number of new stages allowed by the caps met so far. A cap is applied on arrival
at a state with no alpha left, and for caps (kappa, True) also no beta left. count13 instead truncates values in a
backward recursion. The two are equal because a valid path can always be shortened.
The stage bounds come from exact reachable sets of (d_k, g_(k-1)) with no pruning. They use the formula of
`bounds13.bound`, the floors d_9 >= 14 and d_10 >= 17 (p >= 20), the exclusions of (2,2) for k >= 8 and (2,3) for
k >= 13, and N = min(own table for g+h <= 12, N1, N2), with N1 and N2 from `count10.py`.

- Control: with no new rule, my bounds equal `figures/lower_bounds.txt` at every order 18-100.
- **H1 (caps (2, True) <= 4, (3, True) <= 6)**: N(2,2) = 8, N(2,3) = 12, N(2,4) = 16, N(2,5) = 21, N(3,2) = 18, N(3,3) = 24,
  N(3,4) = 31, N(4,2) = 31, N(4,3) = 40, N(5,2) = 48. 50 orders improved, total gain 300. The list of improved orders, from
  42: 113 -> 114 to 100: 349 -> 357, is **identical** to `growth14/logs/h1_bounds.log`. Caps for all kappa >= 2 give the
  same result. The pairs with g+h <= 6 have N <= 31, as stated. (The exclusion "d_(k+2) >= d_k + 7 for k >= 32" holds, as
  everywhere in the count, when min(k, p-k) >= 32.)
- Separately: the kappa = 2 cap alone gives 48 orders and 219 (= cap2T_4). The kappa = 3 cap alone gives 34 orders and 69,
  first at order 64.
- Other candidates, all equal to the notes' table and to `gains1-3.log`: cap2T_6 (36 orders, 69, first 46, p = 100: 351),
  cap2T_5 (44, 142, first 44, 353), cap2T_4 (48, 219, first 42, 355), r3any_9 and r3any_7 (35, 122, first 64, 353),
  cap2F_9 and cap2F_8 (N(2,4) = 13 and 12, 5 orders, 8), r24_15, r24_13, r24_11 (N(2,4) = 17, 15, 15; no change),
  r3any_9 + cap2T_5 (46, 280, 357).
- "cap (2, no beta later) is now effectively 7": caps 7 and 8 leave the whole table N(g,h), g+h <= 12, unchanged, while cap
  6 changes it (`logs/cap7_table.log`). This agrees with the notes.

## 2. Section 3.1, rederived

Independently of NOTES 3.1, I obtained the same model from [G10] Lemma 5. Take y_u in E_(k+1), zero on the stages <= s,
with polynomial u in W1. Let f_i(u) be its entry at stage i > s and g_i = sum_(s<j<i) a_ij f_j. A y_w = y_(Jw),
C y_w = y_(tw) and A^2 y_w - CA y_w + AC y_w = 0 (w in W) give (a), (b), (c). The f_i span W1*. Details I checked:
- dim Lambda = b, since JW has dimension x in W1. D_c = J + t - c is injective: (t-c)w' = -2w has no polynomial
  solution w != 0, since in powers of (t-c) the coefficient m+2 never vanishes. So dim G_c = b.
- Phi_c is the annihilator of JW + (t-c)W, and JW cap (t-c)W is isomorphic to {w in W: ((t-c)w)' in W}. This gives the
  stated formula for dim Phi_c.
- No monomial: the column argument is correct. It also follows inside the model. For w = t^a, (b) and (c) give
  (a+2) g_i(t^(a+1)) = c_i f_i(t^(a+1)), and (a) gives f_i(t^(a+1)) = c_i f_i(t^a). At the first i with
  f_i(t^(a+1)) != 0 this forces c_i = 0 and then f_i(t^(a+1)) = 0.
- The closure criterion is correct. Since the set of reachable f only grows with S, the final S does not depend on the order
  in which functionals are added. A W1 larger than Q_1(W) adds only free functionals (g = 0), so killability depends only
  on Q_1(W). For tests, b should be taken as dim Q_1(W) - x. The author's `closure.py` uses dim W1 - x, with W1 cut out by
  the level-(k+1) rows. That value can only be larger, so a kill would be counted under a weaker bound. For all the
  examples in the notes the two definitions agree, and my searches use dim Q_1(W) - x.

**Model+ [P].** The same argument gives more. Let u, v, z in W1 with Ju + tv = z. Then A y_u + C y_v - y_z is in E_(k+2)
and has polynomial 0, so it lies in F_(k+2). It is zero on the stages <= s, because A is strictly lower triangular. A
nonzero element of F_(k+2) has its first nonzero entry at a pivot, and all pivots are <= s, so the column is 0. Row i gives

    g_i(u) + c_i f_i(v) = f_i(z)   for all (u, v, z) in W1^3 with Ju + tv = z.

The same step, "in F_(j) and zero on the stages before every pivot, hence 0", is used in [G10] Lemma 5 and in
`growth/PROOF.md`, Step 1. (a) is the case (0, w, tw), (b) the case (w, 0, Jw), and (c) follows from (Jw+tw, -Jw, 0)
together with (b). In model+, too, a smaller W1 is easier to kill (restrict a kill sequence to it), so W1 = Q_1(W) is the
most permissive choice.
*No W with W1 = V_(k+1), k >= 2, can be killed in model+.* Suppose every g in S kills t^2..t^(k+1). Take a new f with node
c and g = a coef_1. From (t^i, 0, t^(i+1)/(i+1)): f(t^2) = 2a and f(t^j) = 0 for 3 <= j <= k+1. From (0, t^i, t^(i+1)):
f(t^(i+1)) = c f(t^i), so 2ac = f(t^3) = 0 and 2a = c f(t). If a != 0, then c = 0 and so a = 0, a contradiction. Hence
a = 0, and f is a multiple of coef_1. By induction the closure is contained in <coef_1>, which has dimension 1 < k+1.
`myclosure.py` (`killed(plus=True)`) agrees: the k = 6 and k = 9 examples have closure dimension 1 in model+.
Model+ is not empty: it kills most W with x = 1, b = 2, and x = 2, b = 2 (for example k = 4, chain (1,2,1)).

## 3. The [M] evidence: artifact of the two families?

`myclosure.py` computes the closure mod P over all nodes of F_P, in model 3.1 and in model+.
**Reproduction.** Controls at b = 2: x = 2 is killed (k = 3, E_2(3)) and x = 3 is not. The examples of
`sharp_examples.log` reproduce mod 43, 59 and 101, with the level structure stated in the notes: b, then kappa, then kappa
more. The three single-prime artifacts reproduce exactly over the 21 primes 29-113:
- k = 8, (3,2,0), (7,2,1), x = 5: killed mod 31 only;
- k = 10, (0,-1,1), (7,2,0), (11,2,2), x = 5: killed mod 37 and 41 only;
- k = 9, (7,0,0), (11,2,3), x = 4: killed mod 37 and 101 only.

In each case the closure dimension jumps from 5 to 8 (or from 4 to 7). This agrees with the integer-determinant
explanation. Over Q this remains [M]-level evidence, not a proof.

**Wider families.** These are spaces W = common kernel in V_k (k = 4..11) of a set R of functionals. `search.py` builds R
in six ways:
- chains of E_j(xi) at up to 3 nodes, including derivatives (j >= -2) and low coefficient rows, as in the notes;
- "pair": 2 or 3 single functionals from a dictionary;
- "mixed": two chains with one or two mixed tops E_n(x) + beta E_n'(x'), the type of the rows (4.3) of [G10];
- "sparse": random combinations of 2-3 dictionary functionals;
- "rand": random functionals;
- "cut": a chain space cut by random functionals.

`chain_plus.py` enumerates the chain family systematically: nodes 1, 2, 5, j0 = -1..3, L = 0..2, coefficient rows 0-2,
and k = 4..12. Results, with b = dim Q_1(W) - x and spaces with monomials excluded:

| run | spaces | with x > 2 kappa | killed with x > 2 kappa | largest killed x for b = 2, 3, 4 |
|---|---|---|---|---|
| `search.py` mod 43, model 3.1 | 66,506 | 23,293 | **0** | 2, 4, 6 |
| `search.py` mod 59, model 3.1 and model+ | 31,615 | 11,367 | **0** | 3.1: 2, 4, 6; model+: 2, 4, 4 |
| `chain_plus.py` mod 43 (rechecked mod 59, 101) | 55,710 | 4,965 | **0** | 3.1: 2, 4, 6; model+: 2, 4, 6 |

- Kills at x = 2 kappa were found only in the chain and pair families. All 69 such kills confirmed mod three primes have the
  same form: every chain at a nonzero node starts at E_2 (J^2 f vanishes there). Some also have coefficient rows. The
  mixed, sparse, random and cut families produced no kill at x = 2 kappa: 0 of about 4,500 such spaces tested.
- Twelve kills at x = 2 kappa in the searches, and six at b = 4 in `chain_plus`, held modulo one prime only (more
  single-prime artifacts). None of these has x > 2 kappa.
- For b = 5 the largest killed x found was 5 (bound 8), which says little: the searches seldom produce b = 5 with large x.

So the bound x <= 2 kappa is not an artifact of the two families. Wider families, including the (4.3) type and random
spaces, never exceed it, in model 3.1 or in model+. The cases that reach the bound are, however, all of one type (chains
starting at E_2). The evidence remains [M] and random: it does not exclude spaces of other kinds, or kills that need
algebraic nodes absent from F_P.

## 4. The caution about H1 (Section 2, FINDINGS 182)

These facts are quoted correctly from [CKB] Section 4 and FINDINGS 182:
- (3,1) and (4,1) are killable in the free-reuse relaxation (3 of 215 and 1 of 119 for (3,1); 1 of 112 for (4,1));
- every kill path examined reuses a node;
- no kill path with distinct unused nodes was found (3,477 states).

The interpretation is corrected in Correction 1. Kappa = 1 is the case b = 2 of H1, which is [G10] Lemma 5. The free-reuse
game also misses relation (c) and the requirement that U_(k+1) be killed (the f_i span W1*), both of which Lemma 5 uses.
The second point is my reading of the game's move rule in NOTES2 B ("nu kills a basis of W_x(H)").

## 5. Files

All files are in `realization/checks/growth14_b/`.
- `mygains.py`: own capped count and stage-bound minimization. `python3 mygains.py NAME ...` (about 60 s per candidate).
- `myclosure.py`: closure in model 3.1 and model+ mod P. `python3 myclosure.py` runs the controls and examples.
- `search.py P seconds seed [plus]`: the random families.
- `chain_plus.py P k0 k1 Lmax`: the systematic chain family.
- `logs/gains_own.log` (all candidates), `logs/cap7_table.log`.
- `logs/search43.log`, `logs/search59p_trim.log` (the 3,839 lines for model+ kills with x = 1, b = 2 removed),
  `logs/chain_plus.log`.
