# Checks made while drafting sections/sec2_setting.tex (part 1)

Date: 2026-12-14. Drafter: one AI agent. Laptop only (sympy over Q, about 30 s in all); no workstation job.
Script: `scripts/check_sec2.py`, output `scripts/check_sec2.log` (rerun: `cd scripts && python3 check_sec2.py`).
"SP" = `writeup/proof/short_proofs.tex` (lemma numbers from its build of 2026-12-12, `short_proofs.aux`);
N1, N2, N5, E, O16E, LC, QA as in the section (table in 2.3); README = `cgpt/order14-24/README.md`.

## Citations of SP (numbers)

| cited as | SP label | checked |
|---|---|---|
| Definition 1, Section 1, Section 2.1 | definition before lem:min; subsection 1.2; subsection 2.1 | aux file |
| eq. (3), eq. (5) | eq:cut-bounds, eq:pair | aux file |
| Lemma 2, Corollary 3 | lem:min, cor:common-eigenvectors | aux file |
| Lemma 4, 5, 6 | lem:sep, lem:growth, lem:end | aux file |
| Lemma 8, 9, 10 | lem:reflection, lem:prefix, lem:opening | aux file |
| Lemma 15, Corollary 18 | lem:six, cor:surplus | aux file |
| Lemma 26, Theorem 24 | lem:two, thm:higher (5q-11 = 24 at p = 14) | aux file; text read |
| "proof of Lemma 9, first paragraph" | (K0): row on H killing F_2 with uA = 0, uC = la u is 0 | text read |
If SP is edited, these numbers must be checked again (they are written by hand, not by `\cref`).

## Statements and numbers

| statement in the section | verified against | how |
|---|---|---|
| $\pair{t^i}{t^j}=i!j!/(i+j+1)!$; symmetry; $\pair{Jf}g=\pair f{Jg}$, $\pair{tf}g=\pair f{(1-t)g}$ | README Sec. 1; `o14_casesplit_b` item 1 | sympy (i, j <= 7; rules on an example) + hand (integration by parts) |
| eq. (set-B) $vx=\pair fg$ | SP eq. (5) and Lemma 8 | hand derivation (row polynomial of $v$ is $g(1-t)$) |
| Prop. tight cuts: $b\widehat\mu_1=0$, $c_{24}=1$, $(5,7,9)$ at both ends, dims 11, 14, 17, $E_7=\Ann\hF_6$, $\hE_7=\Ann F_6$ | README Sec. 1; N1 Sec. 2; O16E Prop. 1 (order-16 analogue); `order14_24_a` items 1, 3 | hand; the $b\widehat\mu_1\ne0$ step quotes `realization/order12/NOTES.md` Sec. 2 (read; checked twice per INVENTORY Sec. 1 row 2: `checks/order12/CHECK_ORDER12.md`, `order16_lower_a` item 2.1) |
| Lemma set-cuts (a), (b), formulas (set-T7), (set-T6) | README Sec. 1 (both formulas and the two row identifications); `o14_casesplit_b` item 2 ([P] + [N] controls) | proof written out by hand here; dimension arithmetic checked |
| $K$: coefficients, $\pair K{t^j}=0$ ($j\le6$), $K(1)=K'(0)=1$, $\ang K=1/56$, rank 6 of the six conditions, $K/t$ symmetric | README Sec. 1; `o14_casesplit_b` items 1, 21 ($\kappa=1/56$) | sympy |
| polynomial of $e_{24}$ is $56\,b_{24}K$ | O16E Prop. 1(b) gives the order-16 analogue $72\,b_{29}K$ | hand ($\ang{t^aP}=b_{24}$, $a\le6$) + $\ang K=1/56$ (sympy) |
| shifted Legendre $L_7$: orthogonal to $\PP_6$, $L_7(1)=1$ | README Sec. 1 ("nonzero at the endpoint") | sympy |
| Lemma set-rows (a)-(c) | O16E Secs. 1, 3 (Lemma 1); N5 Sec. 3 (faithfulness lemma) | hand |
| scaling by $\xi$ leaves $F_k$ unchanged, polynomials become $f(\xi t)$ | N5 Sec. 1 ("K becomes K(ct)") | hand (homogeneity of $\mu_j$) |
| opening I: $N_7=f'(1)-(1/c_6-1)(1/c_7-1)f'(0)$, $c_7\notin\{0,1,c_6\}$ | O16E Sec. 3 ("d = -(1/c_6-1)(1/c_7-1)"); N1 Lemma 2 | read; formula for $N_7(t)$ rederived from O16E's $c_7N_7(t)=1-(1-c_7)/c_6$ |
| kernels on $V_4$: $t^2(t-1)^2$ (I), $t(t-1)(t-\frac12)(t-\varkappa)$ (II) | O16E Sec. 3; N1 Lemma 2 | sympy |
| opening II: coefficient $\varkappa^3(6\varkappa^2-15\varkappa+10)$ of $f(1)$ | N1 Lemma 2 ($a=k^3(6k^2-15k+10)$); O16E says only "f(k) - a f(1)" | sympy: unique value with $N_7\circ J\in\spn\{N_5,N_6\}$ on $V_4$ |
| $\Piv F_6=\{2..8\}$, $9\in\Piv F_7$, states, $\Piv F_7=\{2..10\}$ outside $\gamma$ | O16E Sec. 3 (Lemma 2, States, Lemma 3, Corollary); `order16_lower_a` item 3.1 | read |
| $\epsilon_8(c_8-c_9)N_8(q)=0$; in $\beta$, $r_9(C-c_9)\in\spn\{r_7\}$ | O16E "States"; QA NOTES Sec. 4 (beta) | read; the second by the entry at stage 8 (hand) |
| Lemma set-Udims | QA NOTES 1.1; N5 Sec. 5; LC item 11 | hand from (set-T7), (set-T6) |
| $\gamma$: $\det Q_2(q)=0$ (I), $-\varkappa^2(18\varkappa^3-39\varkappa^2+25\varkappa-3)/691200$ (II) | QA NOTES 2.2, `c1_special` | sympy (same value) |
| $t(t-1)q=(6t-3)Jq-6J^2q$ in opening I | QA NOTES 2.2 ($\eta=1,\alpha=6,\beta=-3,\gamma=-6$) | sympy |
| five polynomials rank $\le4$ iff $w\in\{0,1\}$ (I); in II only if $\varkappa^2\cdot$cubic $=0$ | QA NOTES 2.2 (`c1_special`, `c1b_eta`) | sympy (gcd of 5x5 minors $w(w-1)$; Groebner basis in $(w,k)$ contains $k^2\cdot$cubic) |
| $Jq,(t-\chi)q,J^2q,tJq,t(t-\chi)q$ independent off the cubic | QA NOTES 2.3 (`c1_special`) | sympy (Groebner basis of the 5x5 minors contains $k^2\cdot$cubic) |
| P4: $8\chi^4-48\chi^3+109\chi^2-105\chi+35=0$, irreducible | QA `c2_p4`; N5 Sec. 5 | sympy: derived again from "$\int_0^\chi$ vanishes on $U_5(9)+JU_5(9)+tU_5(9)$" with $\chi\varkappa(\varkappa-1)\ne0$ |
| P4: $7\varkappa=21-49\chi+36\chi^2-8\chi^3$ | same derivation | sympy. **Differs in form** from QA ($35k=-24y^4+\dots$) and N5 ($70k=-24y^5+\dots$); all three agree modulo the quartic (sympy). The section states the cubic form and mentions QA's form. |
| Gb: $U_6(12)=\spn\{J^2q,(t-\zeta_1)(t-\zeta_2)q\}$, nodes $\zeta_1,\zeta_2$ twice each, type B | N5 Sec. 5 ("la, la, ka, ka"); QA NOTES 2.3, Q1e | read only (not recomputed here) |
| $d_4=4$ (a): $c_8=c_7$, $\Piv F_6=\{2..7,9\}$, $\Piv F_7=\{2..10\}$, $U_4(8)=\spn\{q_D\}$, $R_5(9)$ faithful, $\chi\notin\{0,1\}$ | N1 Lemma 1; QA NOTES 2.4 and log `c5_d4.log` (kernel line of $q_D$) | read; $q_D$ and $f_0=Jq_D=t^2(t-1)^2(2t-1)/2$ by sympy |
| $d_4=4$: $\dim(V+JV+tV)=5$ iff $\chi\notin\{0,1\}$ | QA NOTES 2.5 | sympy (Groebner basis of minors $=\chi(\chi-1)$) |
| $d_4=4$, A2: four polynomials of rank 4 for every $w$ | QA log `c5_d4.log` (gcd 1) | sympy (gcd of 4x4 minors = 1, univariate, so no common root) |
| $d_4=4$, A1: rank $\le3$ iff $\{c_{12},c_{13}\}=\{0,1\}$ | QA log (Groebner $[a+b-1,b(b-1)]$) | sympy (same basis) |
| $d_4=4$, type B two nodes: only $\{0,1\}$, then excluded | QA log `c5_d4.log` (Groebner bases), CHECK remark 5 | read only |
| Lemma set-types (a), (b), $x_{12}\ne0$ | README Sec. 1; N1 Thm 1; LC item 17; `o14_casesplit_b` item 3 | hand (written out here) |
| A-A center: entry of $Zx$ at 13 is $(c_{12}-c_{13})a_{13,12}x_{12}$; both factors zero gives a monomial | README Sec. 6 first paragraph; `o14_casesplit_b` item 8 | hand |
| case list and counts (9 B-B pairs by left state 4+3+2, plus IIb-IIb) | simplifications/README "Nine B-B pairs"; `o14_casesplit_b` Sec. 2 | hand |

## Departures from the sources (see also the report)

1. Lemma set-cuts proves the README's two row identifications in the form "T_7(s) maps onto R'_6(24-s) with kernel
   e_24; T_6(s) maps isomorphically onto R'_7(24-s)", with the functional $g\mapsto\pair fg$; the formulas
   (set-T7), (set-T6) are derived from it. The README states the same facts more briefly.
2. The two-step order for $\gamma$ and $d_4=4$ follows QA, CHECK.md Sec. 2 (repair of LC item 14). In the first step
   only the other end's $\Piv F'_6\subseteq\{2..9\}$ (its own first-step fact) is used, through Lemma set-Udims.
3. The P4 relation for $\varkappa$ is written in the cubic form (equivalent modulo the quartic).
4. The type lemma is stated under hypotheses that also cover $\gamma$ ends with $\varpi=10$ and $d_4=4$ ends
   ($\Piv F_6\subseteq\{2..9\}$), since both second steps use the A/B split.
