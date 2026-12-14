# Symbols introduced or used in sections/sec2_setting.tex (part 1)

Symbols from `writeup/proof/short_proofs.tex` used unchanged: $\mathcal W$, $|w|$, $\tau_w$, $\gamma(\tau)$ (density),
$(A,C,\eta,b)$, $c_i$, $\one$, $\mu_j$, $\widehat\mu_j$, $E_\ell$, $F_\ell$, $\hE_k$, $\hF_k$, $J$, $J^*$, $\ang{f}$,
$\PP_k$, $\Pi$, $e_n$, $u_3,u_4$ (rows of the opening lemma), $\xi$ (opening scale $c_4=c_5$), $\lambda$ (a generic
eigenvalue, only in "uC = \lambda u"-type statements).

| symbol | meaning | where defined |
|---|---|---|
| $\K$ | field of characteristic zero (macro `\K`, blackboard K) | section opening |
| $p=14$, $n=24$ | order, number of stages | section opening |
| $D(1)$ | Butcher's simplifying condition, $b\widehat\mu_1=0$ | 2.1 |
| $d_\ell$, $d'_\ell$ | $\dim F_\ell$ at the left / right end | 2.1, 2.2 |
| $\Piv X$ | pivots (first nonzero positions) of a column space | 2.1 |
| $V_k$ | $t\,\PP_{k-1}$, polynomials of degree $\le k$ vanishing at 0 | 2.1 |
| $\Ann X$ | annihilator (rows of a column space, or columns of a row space) | 2.1 |
| $\pair fg$ | reflected pairing $\int_0^1 f(t)g(1-t)\,dt$ | 2.1, eq. (set-B) |
| prime $'$ | object of the reflected tableau ($E'_k$, $F'_k$, $T'_k(s)$, $R'_k(m)$, $d'_k$, $\varpi'$); its stage $i$ is stage $25-i$ | 2.2 |
| "left end", "right end" | the tableau and its reflection | 2.2 |
| $T_k(s)$ | columns of $E_k$ vanishing on stages $1..s$ | 2.2 |
| $U_k(s)$ | polynomials of $T_k(s)$ ($\subseteq V_k$) | 2.2 |
| $R_k(m)$ | rows supported on stages $2..m$ (on columns with first entry 0) annihilating $F_k$ | 2.2 |
| $N_r$ | functional $f\mapsto r f(C)\eta$ of a row $r\in R_k(m)$ on $V_k$ | 2.2 |
| faithful | $R_k(m)$ with $N_r=0$ only for $r=0$ | 2.2 |
| $L_7$ | shifted Legendre polynomial of degree 7 on $[0,1]$ (local to a proof) | Lemma set-cuts proof |
| $v_0$ | a row of $\Ann E_6$ with nonzero entry at stage 24 (local to a proof) | Lemma set-cuts proof |
| $K$ | $t-27t^2+225t^3-825t^4+1485t^5-1287t^6+429t^7$; polynomial of $e_{24}$ is $56\,b_{24}K$ | Lemma set-K |
| $Z$ | $A^2-CA+AC$ | 2.3 |
| $r_m$, $N_m$ | row of highest order ending at stage $m\le10$, and its functional | 2.3 |
| $\varkappa$ | the double node $c_6=c_7$ of opening II (scaled units) | Lemma set-opening |
| $q$ | opening polynomial: $t^2(t-1)^2$ (I), $t(t-1)(t-\frac12)(t-\varkappa)$ (II); spans $U_4(7)$ | Lemma set-opening |
| $x_q$ | the column of $T_4(7)$ with polynomial $q$ | Lemma set-opening |
| $\epsilon_7,\epsilon_8$ | coefficients in $r_9A=\epsilon_7r_7+\epsilon_8r_8$ | Lemma set-opening |
| $\delta_5,\delta_6$ | coefficients in $r_7A=\delta_5r_5+\delta_6r_6$ (local to a proof) | proof of set-opening |
| $\alpha,\beta,\gamma$ | states (names only, never scalars in this section) | Lemma set-opening |
| $\Ia,\Ib,\IIa,\IIb$ | opening states | after Lemma set-opening |
| $\varpi$, $\varpi'$ | last pivot of $F_7$ at the left / right end | 2.3 |
| $[\cdot]$ | Iverson bracket (as in short_proofs) | Lemma set-Udims |
| $\chi$ | node $c_9$ (scaled) at an end in state $\gamma$ or with $d_4=4$ | Lemmas set-gamma, set-d4 |
| P4, Gb | the two families of $\gamma$ ends | Lemma set-gamma |
| $\zeta_1,\zeta_2$ | the two nodes of stages 9-12 at a Gb end | Lemma set-gamma |
| special $q$ | opening I, or II with $18\varkappa^3-39\varkappa^2+25\varkappa-3=0$ (local to a proof) | proof of set-gamma |
| $\psi,\theta_0,\theta_1,\theta_2$ | node and coefficients of the special relation (local to a proof) | proof of set-gamma |
| $i_1$ | first stage with $(Ax_q)_{i_1}\ne0$ (local) | proof of set-gamma |
| $\epsilon_9$ | coefficient in $r_{10}A=\epsilon_9r_9$ (local) | proof of set-gamma |
| $q_D$ | $t(t-1)(5t^2-5t+1)$, spans $U_4(8)$ when $d_4=4$ | Lemma set-d4 |
| $f_0$, $x_0$ | $Jq_D$ and its column in $T_5(11)$ (local) | proof of set-d4 |
| type A, type B | $T_5(11)$ a line / zero | Lemma set-types |
| $\tilde x$ | $Cx$ (local to a proof) | proof of set-types |
| A1, A2 | A-A subcases ($a_{13,12}=0\ne c_{13}-c_{12}$; $a_{13,12}\ne0=c_{13}-c_{12}$) | 2.4 |
| N1, N2, N5, E, O16E, LC, QA | abbreviations of source notes and checks (table in 2.3) | 2.3, "Sources" |

Possible conflicts to watch when merging:
- `\K` (field) and $K$ (the end polynomial) are different glyphs but the same letter.
- $\varkappa$ replaces the sources' $k$ for the opening-II node, because $k$ is an index ($\hE_k$, $\PP_k$, $V_k$).
  Other drafters may use $k$ or $\kappa$; README Section 9 uses $\kappa=1/56$ (which equals $\ang K$).
- $\chi$ is $c_9$ only in the $\gamma$ and $d_4=4$ lemmas; README/other sections may use $x$, $X$ or $y$ for the
  stage-nine node.
- $\epsilon_j$, $\delta_j$, $\theta_j$, $\psi$ are local scalars; they should not be reused with other meanings.
- The Gb nodes $\zeta_1,\zeta_2$ are called $\lambda,\kappa$ (or la, ka) in the sources.
- The sources write $V=U_5(9)$; this section avoids $V$ (conflict with $V_k$) and writes $U_5(9)$.
- The sources write $h$ for $b\widehat\mu_1$; this section writes $b\widehat\mu_1$.
