# A 19-stage method of order 12 proved by exact field arithmetic

**[P,X,Q]** The archived small-coefficient tableau has classical order exactly 12. Its coefficient field is a real field of degree **192** with an explicit tower of degrees **12, 2, 8**. The octic is defined over the first field alone. The proof below establishes the twelve construction equations, all 131 nonvanishing hypotheses in the repeated-midpoint chart, and the additional right rank condition. The all-tree argument then gives all 7,813 order conditions as identities. The general stage lower bound gives 19. [All-tree argument, Sections 1–5](../../realization/checks/one_more_order12_nonlinear/CHECK.md) · [Repeated node, Section 6](../../realization/one_more/order12_opt/NOTES.md) · [Stage lower bound](../../realization/growth/PROOF.md)

**[P,X]** On the regular repeated-midpoint component specified below, every tableau contains a degree-24 subfield, regardless of the tail parameters. **[M]** Two finite-field searches for special tail parameters gave no smaller-field candidate among the regular specializations tested. **[Q]** The project has a different 19-stage choice reported over a degree-96 field. These results leave the minimum field degree among all 19-stage tableaux open. [Degree-96 construction, Sections 3–5](../../realization/one_more/order12_exact/NOTES.md)

**[X] Files.** [relations.txt](relations.txt) gives the three monic relations in the requested `var d`, `var z`, `var h` syntax. Together with the [tableau instructions](../order12-exact/rk12_19_exact.txt) and the three rational root selections below, it specifies all 190 coefficients. The verification uses exact rational and finite-field operations throughout. The [proof log](check.log) records the checks. The full expanded tableau and a Lean formalization were not produced. Section 6 gives the exporter, measured coefficient heights, and the size estimate.

## 1. The defining relations and the real embedding

**[P,X]** The generators are physical stage coordinates $d=1-c_{16}$, $z=c_9$, and $h=1-c_{14}$. Let $P$ be the degree-12 polynomial in the original tableau file. The first two monic relations are $P(d)/2415265875=0$ and $z^2+\ell(d)z+k(d)=0$. Write $K=\mathbb Q(d)$, and let $\rho\in K$ be the output `rho` of the circuit. The four nonleading coefficients of the monic quartic $N(W)=\sum_{j=0}^4 n_j W^j$ are given in [quartic.json](quartic.json), in ascending powers of $W$, each coefficient in ascending powers of $d$. The last relation is
$$
H(h)=\sum_{j=0}^4 n_j\,[h(d-h)]^j(1+\rho h)^{4-j}=0.
$$
The $j=4$ term makes $H$ monic of degree eight. Section 2 proves that it defines the original tail root.

**[X]** The following decimal endpoints denote exact rationals. For $d$, the ordinary Sturm count is one. For $z$ and $h$, transform the interval $(u,v)$ to the positive half-line and compute the signs of the coefficients of $(1+X)^n F((u+vX)/(1+X))$. Each sign in $K$ is obtained by the rational Sturm–Tarski query for $(P,P' g)$ on the chosen $d$ interval, where $g$ is the corresponding coefficient reduced modulo $P$. A single sign variation, with opposite endpoint signs, isolates one simple real zero.

| Generator | Open interval | Exact test |
|---|---|---|
| $d$ | $(0.65503006600555,\;0.65503006600556)$ | Sturm count 1 |
| $z$ | $(0.85942828219567,\;0.85942828219568)$ | $-,+,+$ |
| $h$ | $(0.87769110881021917262455133096259372855,\;0.87769110881021917262455133096259372856)$ | $+,+,+,+,+,+,-,-,-$ |

**[P,X] Field degree.** $P$ is irreducible over $\mathbb Q$ by exact factorization. At the simple place $p=101,d=12$, the second relation reduces to $z^2+13z+45$, with nonsquare discriminant 90. At $p=1009$, the simple roots $d=852,z=636$ give the octic
$$
 h^8+222h^7+846h^6+402h^5+971h^4+226h^3+329h^2+548h+558,
$$
which is irreducible over $\mathbb F_{1009}$. At each place, simple lifting embeds the preceding field into $\mathbb Q_p$. A monic polynomial integral there with irreducible reduction is irreducible over $\mathbb Q_p$, hence over the preceding field. This proves $[\mathbb Q(d,z,h):\mathbb Q]=192$. The three generators are recoverable from the tableau by row sums, so the tableau itself generates the whole field. [tower.py](tower.py) · [middle.py](middle.py)

## 2. Proving the quartic identity over characteristic zero

**[P,X]** Set $w=h(d-h)/(1+\rho h)$. Writing $r$ for the output `r3`, the exact rational-function identities in $K(z)(h)$ are
$$
r=R_1(w)/S_1(w),\qquad \mathrm{tail}=N(w)/D_4(w).
$$
The subscripts bound the respective degrees. Both fits, with monic numerators, are in [rational_fits.json](rational_fits.json). Nine exact sample evaluations generate them. The following separate degree certificate proves them. [identity.py](identity.py)

**[P] Degree accounting.** Represent a nonzero register, up to a nonzero constant, as a product $\prod F_i(h)^{e_i}$ of polynomial factors with integer exponents. Multiplication and division just combine the exponents. At an addition or subtraction, remove the componentwise minimum of the two exponent vectors. The two remaining terms are polynomials. The degree of the new factor is bounded by the larger of their two degree sums. This requires neither expansion nor irreducible factorization. A finite-field run proposes three additional identically zero registers. For each one the program proves the stripped numerator is zero at more distinct rational points than its degree. It also checks that the factors cancelled at those test points are nonzero. Each check depends only on earlier registers.

**[X]** Before substituting the fit for $r$, its cross-multiplied identity has degree at most 11. The three additional zeros, at registers 3009, 3011 and 3999, have degree bounds 31, 31 and 15. After substituting $r$, the terminal fraction has numerator and denominator degrees at most 112 in $h$. The fitted fraction has both degrees at most eight after substitution for $w$. The cross-multiplied difference therefore has degree at most **120**. The program verifies it at **all 121 points $h=2,3,\ldots,122$**, in $K(z)$, and verifies the earlier relations on the requisite subsets. This proves the rational-function identity. At the field point in Section 3, $D_4(w)$ has residue 27196 and $1+\rho h$ is a unit. Thus substituting the root of $H$ gives the original scalar equation exactly.

**[P,X]** The other two nonlinear equations are the endpoint defect and the zeroth weighted squared defect. For fixed $h$, the unmixed endpoint defect is affine in $1/r$ since the endpoint weight of the normalized opening is $1/2-1/(6r_2)+(1-2r_2)/(12r_2r)$. Subsequent endpoint components are linear combinations of the preceding ones divided by fixed nodes. The formula from two evaluations in `method.tail` sets this defect to zero. For the repeated reflected node $y_0=1-d$, mixing the two stages leaves $S_1-y_0 S_0$ unchanged, where $S_j=\sum_i b_i c_i^j t_i^2$. The remaining equation $S_0=0$ is linear in $u=\theta/(1-\theta)$ after multiplication by its affine denominator. The circuit solves this equation. Consequently the quartic gives $S_1=0$ as well. All divisions used here have nonzero images at the place below. [Endpoint and mixing identities](../order12-exact/README.md) · [Rational formulas](../order12-exact/method.py)

## 3. All order conditions and a control

**[X]** Direct arithmetic in $K(z)$ gives zero for the original nine middle equations, both from the circuit and from the half-tableau constructor. For nonvanishing take the simple place
$$
 (p,d,z,h)=(100019,36906,85902,94510).
$$
Each rational constant and each division used in the evaluated circuit is defined there. A nonzero residue proves the element is nonzero in the characteristic-zero field. More explicitly, the monic triangular presentation over $\mathbb Z_{(p)}$ is free on the tower basis and injects into its rationalization, which is a field by Section 1. Reduction is a ring map on this presentation localized at the divisors used at the selected point. All its characteristic-zero embeddings preserve the resulting nonvanishing, including the real one. A zero residue alone would give no equality in characteristic zero.

| Nonvanishing tests [X] | Count |
|---|---:|
| Left opening, evaluations on kernels, and $c_2$ | 11 |
| Left stage normalizations and determinant of $t,ct,cL(c)$ on stages 5, 7, 8 | 7 |
| Reflected opening, node and mixing conditions | 14 |
| Reflected stage normalizations | 3 |
| Left versus reflected node differences | 88 |
| Final scaling entries $\eta_{12},\ldots,\eta_{19}$ | 8 |
| **Total** | **131** |

**[P,X,Q]** The generic test $c_8-a/2\ne0$ fails identically here. The repeated-node proof applies because the prescribed stage-8 row is supported at stage 5, where $c_5=a\ne c_8$, and the later rows of order at least five vanish at stage 3. The repeated-node checker includes $c_2\ne0$. The separate $5\times5$ minor for the reflected defect space has residue **32379**. [residues.json](residues.json) gives each named residue. These facts and the twelve exact equations imply all rooted-tree identities through order 12 by Lemmas 1–3 and the construction in Sections 2–5 of the original proof. [Repeated-node argument](../../realization/one_more/order12_opt/NOTES.md) · [Classical-order proof](../../realization/checks/one_more_order12_nonlinear/CHECK.md)

**[P,X]** The order-13 star residual $\sum_i b_i c_i^{12}-1/13$ has residue **1085**, so the method has order exactly 12. Adding one to $a_{19,1}$ changes the order-two residual from zero to **57767** modulo the same prime. [guards.py](guards.py) · [Verification log](guards.log)

## 4. A lower bound on the field for the repeated-midpoint component

**[P,X] Scope.** Assume the regular left rank chart of the project with $c_8=c_3=a/2$, and the free-$c_{11}$ component satisfying the three reflected moment recurrences below. The left nodes $0,a/2,a,x=c_6$ are distinct and the normalized degree-five kernel is one-dimensional. No restriction on the final opening parameters is needed. The argument does not cover the separate determined-$c_{11}$ component or the A-II opening.

**[P,X]** Put $N_0(t)=t(t-a)(t-a/2)(t-x)$. The cofactor construction in scaled left coordinates gives a kernel polynomial proportional to $F=J N_0$, where $J$ integrates from zero. The checker verifies this by polynomial cross-products before any parameter specialization. Write $F'=t(t^3+Bt^2+Ct+E)$ and $p_j=\int_0^1(1-t)^{j+1}F(t)\,dt/[j(j+1)]$. The equations $p_{j+1}=d p_j$ for $j=2,3,4$ are linear in $B,C,E$. Their determinant is proportional to $D=165d^3-180d^2+54d-4$. A replaced-column determinant is coprime to $D$, ruling out $D=0$. For $g(t)=t^3+Bt^2+Ct+E$, both $g(a)$ and $g(a/2)$ vanish. After clearing denominators, the resultant factors as a constant times $D$, the numerator of $E$, and $P(d)$. The constant term $E=-a(a/2)x$ is nonzero here. Thus $P(d)=0$, and the linear subresultant gives a unique $a\in K$ with $x=-B-3a/2$.

**[P,X]** The stage-9 functional annihilates $J V_8$. On polynomials of degrees 1 through 6 it therefore factors through the three derivative traces $f'(0)$, $f'(x)-T f'(a)$, $f'(a/2)-U f'(a)$, where $T,U$ are the evaluation ratios of the two rows defining $V_8$. Since it also annihilates $(t-z)N_0$, $(t-z)tN_0$ and $tL'_6(t)$, the determinant of their three trace vectors vanishes. Normalizing this determinant gives the quadratic of Section 1, irreducible over $K$. As $d$ and $z$ are stage coordinates, every tableau on this component has field degree **divisible by 24**. This rules out rational coefficients and towers of square roots over $\mathbb Q$ on this component. [Symbolic cofactor construction](../../realization/one_more/order12_exact/half_flint.py) · [Exact elimination](middle.py)

## 5. Smaller-field searches

**[M]** For 64 rational pairs $(c_{11},r_2)$, [search.py](search.py) computed 242 squarefree modular octic factorizations on degree-one places of $K(z)$. For every pair, the intersection of the possible factor degrees excludes both 1 and 2. One specialization encountered a pole. The first trial used the original endpoint probes $3/5,2/3$ and failed whenever $r_2$ equalled a probe. The reported search uses $5/8,7/9$ throughout, disjoint from the grid.

**[M]** A second search fixed $(c_{11},h_6)$ and used $r_2$ as the variable. It included rational choices and simple expressions in the middle nodes. Of 414 parameter pairs, 369 gave squarefree quartics in the tested charts. None of those 369 retained degree 1 or 2 across all its tested places. The other 45 gave no regular quartic in their first three attempted places and remain unresolved. The log lists the pairs and the failed specializations. [search_quartic.py](search_quartic.py) · [Octic log](search.log) · [Quartic log](search-quartic.log)

**[H]** These searches prioritize other choices for a smaller-field construction. Promoting their results to characteristic zero would require a degree and good-reduction proof for the corresponding characteristic-zero numerator at each parameter choice. The characteristic-zero tail certificate above is for the archived small-coefficient choice only.

## 6. Size, reproduction and compute limits

**[X]** The three monic relations occupy **253,356 bytes**. The greatest height $\max(|m|,n)$ of a reduced rational coefficient $m/n$ in those relations has **1,306 decimal digits** (4,337 bits). In the requested reduced power basis $d^i z^j h^k$, the single weight $b_{18}$ already occupies **670,814 bytes** on its `b` line, with 96 nonzero rational coefficients and maximum height of **3,523 digits**. The node $c_{17}$ alone takes 306,117 bytes as a polynomial. The exact exporter uses reduced monomials and divides only by integers. Its pilot file passed the project's `tabio.read_tableau` parser. [Expansion log](export-weight.log) · [Node size log](size.log)

**[M,H]** In a symbolic finite-field profile 105 of the 190 coefficient expressions vary with $h$. Pricing those at the measured $b_{18}$ line gives approximately **70 MB** before the remaining rows. This is a planning estimate. The actual maximum tableau height is at least 3,523 digits; the full maximum and file size were not measured. The full expanded file was omitted. [export.py](export.py) generates it if needed. The proof uses the relations and circuit directly and does not require a full `spancheck` run.

**[X]** Reproduce the characteristic-zero proof from the project root. The following commands use Python 3.13.9, python-flint 0.9.0 with FLINT 3.6.0, and SymPy 1.14.0. The scripts are deterministic and single-threaded. No seeds or random sampling are used. The finite-field proposals for the degree proof use $p=1000033$ at $(d,z)=(995262,169975)$; the proof checks the proposed zero identities over $K(z)$. The two search scripts contain their fixed prime lists.

```sh
cgpt/order12-exact-2/run_all.sh
```

**[X] Environment.** With a fresh Python installation, create a virtual environment and select its interpreter for the runner.

```sh
python3 -m venv /tmp/rk12-cert-env
/tmp/rk12-cert-env/bin/python -m pip install python-flint==0.9.0 sympy==1.14.0
PYTHON=/tmp/rk12-cert-env/bin/python cgpt/order12-exact-2/run_all.sh
```

**[X]** To regenerate the fitted input, repeat the smaller-field searches, measure the node, or write the verified single-weight pilot, run the corresponding command from the new folder.

```sh
cd cgpt/order12-exact-2
python3 -B discover.py
python3 -B search.py
python3 -B search_quartic.py
python3 -B size.py
python3 -B export.py --entries b18 --output /tmp/rk12-octictower-b18.txt
```

**[X]** The complete expansion is a separate target. After generating the file, the following invokes the existing exact span checker. These two larger commands were not run to completion.

```sh
python3 -B export.py --output /tmp/rk12-octictower-full.txt
python3 -B ../../realization/checks/tools/spancheck/spancheck.py /tmp/rk12-octictower-full.txt 12
```

| Computation [X, or M for searches] | Time, one core | Peak sampled RSS |
|---|---:|---:|
| Exact middle identities and branch lower bound | 0.8 s | 76 MiB |
| Discovery of both rational fits | 17.7 s | 86 MiB |
| Rational-function identity proof | about 54 s | 93 MiB |
| Tower degrees, sign tests, readable relations | 0.3 s | 34 MiB |
| All nonzero witnesses and the control | 0.2 s | 33 MiB |
| Two modular parameter searches | 1.0 s and 3.9 s | 67 and 69 MiB |
| Reduced $r_3$ and $c_{17}$, modular support count | 0.4 s | 39 MiB |
| Export $b_{18}$ and parse its pilot file | 2.7 s | 56 MiB |
| Separate pilot $b_{19}$ | 31.2 s | 136 MiB |

**[X] Limits encountered.** An attempt to recover every polynomial factor of the intermediate rational functions exceeded 56 s (116 MiB). The first version of the degree-bound check, including rediscovery of its inputs and repeated inversions, also exceeded 58 s (118 MiB). The proof above uses degree bounds and cached inverses and passed within the local budget. A direct expansion of $a_{14,3},a_{13,3},b_{18}$ stopped at the 53 s exploratory cap (173 MiB). The reported weight size is from the separate completed $b_{18}$ export. The exact all-tree proof, the coefficient-height measurements and the modular searches have separate logs.
