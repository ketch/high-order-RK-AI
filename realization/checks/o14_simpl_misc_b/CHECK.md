# Check B: remaining simplifications for order 14 / 24 stages (IIβ/IIβ, derivative pairing, organization)

Date: 2026-12-14. One independent checker (AI agent); check A's folder not read. Source:
`cgpt/order14-24/simplifications/README.md`, sections "IIβ with IIβ", "Direct invertibility of the derivative pairing",
"Organization". Details and notation: `NOTES.md`. Code `code/`, output `logs/`. Labels: [P] argument, [X] exact
computation here, [M] modulo a prime, [D] own tally of stored exact team data, [Q] quoted.

## Verdicts

| # | claim | verdict | basis |
|---|---|---|---|
| 1a | deg tau <= 3*4883 + 108 = 14757 by the round-10 principal divisor inequality; the 4,883 pole identification is only a control | **correct** | [Q] FINDINGS 240 (twice checked); [P] the bound uses inequality (1) and the exhaustion, not the sharpness part |
| 1b | the positive orders of tau on the round-10 Newton groups sum to 397 = 88 (round 7) + 309 (round 8) | **correct** | [D] own tally over exact team data (round10_b, round8_b, o14_qi_B2) for 75 of 78 groups, ChatGPT's columns not summed: 224 with c -> 0, 173 with c -> infinity; the 88 are b1, g1, bX2, p354, p361, p452, p461; the other 3 groups have v(tau) <= 0 (ChatGPT; [M] team) |
| 1c | 64 from the 32 origin branches | correct | [Q] FINDINGS 237, 246 |
| 1d | 13829 + (419 + 48) + 64 + 397 = 14757 | **correct** [X] | same places as the twice-checked 13,829 + 691 + 237: 691 = 467 + 224, 237 = 88 + 85 + 64 [D] |
| 1e | disjointness, no double counting | **correct** | [P]; round-7 scale-zero bases avoid k = 1, infinity and q = 0 ([M] at 1,000,003 for the degree-110 and -80 supports, [X] for the rest); origin group separated by its own first edge; the 88 counted once (as Newton groups) |
| 1f | generic nonvanishing of tau from a witness or a local evaluation | **correct** [P] | any finite order at one place; C irreducible over Q and tau defined over Q carry it to all geometric components |
| 2 | [P] H(a,d) = B(a',d) - kappa a'(0)d'(0) is invertible, by the direct argument | **correct** [P, X] | written out independently (NOTES 2.1); all identities, including B(ta',g) = B(a',g) - B(a,tg') - B(a,g) and B(ta',Jg) = B(a,(1-t)g - Jg), checked symbolically for generic a, g in V_6, with a negative control; "by reflection suppose a'(0) = 0" is justified by symmetry of B and H |
| 2' | what it replaces | | the Cauchy-determinant step of README Sec. 9 and, for invertibility, the use of the four nonzero endpoint derivatives, distinct nodes and disjoint spectra; still uses the annihilator identity and the consecutive-monomial lemma. The replaced text was checked twice (`o14_casesplit_a` items 9.5-9.7, `o14_casesplit_b` item 21, cited in FINDINGS 231; algebra again in FINDINGS 236). The nonzero-derivative lemma remains needed for h, H != 0 in z = F/H, w = (E-F)/H |
| 3a | branch 1 can rest on the membership certificate alone, without the degree-5418 projection | **correct only in part** | the README Sec. 8 finiteness/degree-count paragraph (2810, 2608, 26,080) is not used by the certificate [P]; but the twice-checked proof that <Gr> is inside I' (FINDINGS 245, 249) uses u_b, which **is** the degree-5418 resultant (degree bound and nonzero top coefficient mod p). Without it, step (1) rests on Singular's std over Q, which is not checked twice |
| 3b | in A2, independent central columns imply w(1-w) != 0, so the endpoint proof for the double-quartic ideal is unnecessary | **correct** [P] | README Sec. 6 (checked twice): K in the span of four columns divisible by t^2 at w = 0 is impossible (K'(0) = 1); reflection for w = 1. The endpoint section of `quartic-certificate.md` only removes w = 0, 1; the norm argument for w != 0, 1 does not use it |
| 3c | corrected order of the gamma reduction; shorter d_4 = 4 case of `o14_qi_A_a` | **order: correct** [P], supported by LC item 14 and o14_qi_A_a. **d_4 = 4: correct where checked** [X, P] (all algebraic sub-claims of the type-A cases and the final contradiction q = -60(1-u) recomputed; the generalization of E Sec. 6 confirmed); type-B part not redone | `o14_qi_A_b` covers only N3 Lemmas 1-2 (test B) and quotes Q1; it does not check the order or d_4 = 4. Before this check the shorter d_4 = 4 route had one check (o14_qi_A_a's own derivation) |

## Errors or gaps found

1. **Claim 3(a) overstated (moderate, organizational).** "Omitting the preliminary degree-5418 projection" is fine for the
   README paragraph, but the resultant of degree 5418 (u_b) is an input of the independent, twice-checked proof of
   dim Q[x]/I' <= 510 (FINDINGS 245, 249) on which the certificate rests. The write-up must keep u_b there (or cite
   Singular over Q, checked once).
2. Claim 2, wording (minor): "a' annihilates JU'" uses a(0) = 0 (B(a', Jg) = B(a, g)); "the last equality uses the mutual
   moments" means B(a,(1-t)g) = B(ta,g) = 0 and B(a,Jg) = B(Ja,g) = 0. The proof is complete otherwise.
3. Claim 1 (limit of independence): no Puiseux tree or Laurent series was recomputed here; the values tallied are the
   team's exact computations from the curve (three earlier checks). q1, q6 and z have only modular team values, which does
   not affect the lower count.

## Commit?

Yes: `NOTES.md`, `CHECK.md`, `code/` (four small Python scripts), `logs/` (four small text logs). No workstation files.
