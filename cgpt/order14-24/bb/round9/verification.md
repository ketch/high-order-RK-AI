# Round 9 verification and costs

**[X, M] What ran.** The [log](checks.log) contains the small checks, the 324-sheet rational fibre at $3/1$, a synthetic row there, the size-four exact determinant controls, and full-size **modular** rank and timing data. No workstation jobs were launched. No integer pencil is present. [P] The fibre and determinant tests below, if passed on the same immutable row files, would suffice. [H] The implementation of the determinant test is a reference algorithm. Its projected cost is prohibitive. The one-fibre timing does not estimate determinant time.

## [X] Inputs and quick checks

Run from this directory. Use absolute paths. The second directory argument is the build directory from [round eight](../round8/run_all.sh), with its verified curveq and iib files. For the optional pilot it should also contain the round-eight rows export at 1,000,003. The curve is written by the two-stage CRT. The input digests are checked by the small target. Use fresh work directories. All loops and prime choices are deterministic. No random seed or msolve is used.

~~~sh
w=$(mktemp -d)
b=/tmp/rk8work
sh run_all.sh "$w" "$b" small
sh run_all.sh "$w" "$b" pilot
python3 targets.py "$b/content" "$b/secondcontent"
~~~

[X] The last two arguments are the text outputs of the round-eight content jobs at 1,000,003 and 1,000,033 in that order. Tested with Apple Clang 16.0.0, C++17, FLINT 3.6.0, Python 3.13.9, SymPy 1.14.0 and NumPy 2.3.4. Keep assertions enabled in C++ and Python. The earlier scripts should use SymPy 1.14.0. The shell wrapper sets single-threaded library limits. For individual commands set those same environment variables. All workstation batches below require supervisor-assigned physical cores and capped, pinned workers per project instructions.

## [P, X] The rational fibre

A large power-basis denominator is avoidable. For each required element $r$ of $\mathbb Q[X]/C(a/b,X)$ store the unique degree-below-324 representative of $v r$, where $v$ is the $X$ derivative of the moving equation with the sampler's scalar normalization. The verification only needs a **common unit** $v$. No scalar conversion of the primitive CRT file is necessary. This derivative weight is useful because in Lagrange interpolation the factors $1/C_X$ cancel. The list in [probe.hpp](probe.hpp), in order, is
$$
 1,D,c,T,s,\beta,\tau,\quad
 Z_{1,1},\ldots,Z_{2,6},\quad L_{11},\ldots,L_{22},\quad
 (D^jc^\ell)_{\ell=0,\ldots,5;\ j=0,1,2}.
$$
Here $Z$ denotes the kernel basis with identity in columns 5 and 6. Raw records are a native 32-bit prime followed by $41\cdot324$ native 32-bit residues, increasing powers of $X$. [recon.cpp](recon.cpp) uses nonnegative CRT for rational reconstruction, expands the denominator per block by lcm and reserves four primes for discovery checks. Short reconstruction exits with status 2. Each proposed block is a positive denominator followed by a FLINT integer polynomial. The procedure is heuristic only until verified.

[P] [fibre.cpp](fibre.cpp) checks the specialized homogeneous moving polynomial, primitive over the integers, against the monic modular fibre at one good prime. The prime establishes full degree, separability, invertible common weight, opening guards, pivot units and uniqueness of the common node and scale. More explicitly, the quadratic remainder of the scale resultant has unit leading coefficient and the cubic modulo that quadratic has unit linear coefficient. The regular scale remainder chain ends with a linear polynomial of unit leading coefficient. These unit tests lift in the localized rational fibre, exactly as in [round seven](../round7/degree.md). Thus any rational tuple satisfying the original equations with these units is the desired tuple. Equality of the proposed reductions to the verified sample also proves the kernel and derivative pairing ranks. Modular matching by itself would not prove the lifted values.

[P] The program checks the products giving all 18 monomials, the six scalar rows, all kernel constraints and $LH=P$ in the moment representation of the [main note](README.md). It computes $S$ in the free columns and verifies $\det(\operatorname{tr}(LS)I-\operatorname{tr}(S)L)=\tau$. Operator membership follows from the generic integration identities of [round six](../round6/README.md) with regular denominators. Powers of $v$ are matched before testing identities. For instance $U_j=n_j(vc^{j-1})$ has weight one and the computed second vector $M$ has weight three. In the first scalar row one must include $c$ to convert this normalization back to the original zeroth moment. Each equality is an ordinary polynomial difference over the rationals. Test divisibility of its integer numerator by primitive $C$ via FLINT. Gauss's lemma justifies this operation. The program also rejects a perturbation by one.

[P] [rows.cpp](rows.cpp) reads the unchanged round-eight integer row format. It evaluates the coefficient arrays homogeneously at $a/b$ and assembles two polynomials $R_A,R_B$ by summing their degree-17 blocks times the corresponding derivative-weighted monomial. Check that
$$
 C\mid v R_A-(v\tau)R_B .
$$
This avoids constructing 648 dense rational vectors. The first row check includes a perturbation of the constant basis coefficient. Use [sites.py](sites.py) to enumerate reduced rationals and audit logs. Each row needs 343 distinct successes by the new estimate. Testing 446 works as well. A bad site can be skipped, a short lift retried with more primes. A proposed row failing an identity on a certified fibre is a failure of that row. Do not discard such a fibre.

~~~sh
python3 sites.py list 510 > "$w/sites"
# One worker per site. Example for the measured site.
sh run_all.sh "$w" "$b" site 3 1 3300 > "$w/ok-3-1"
"$w/rows9" "$b/curveq" 3 1 "$w/site-3-1.rur" 65536 0 1 control
# After lifting the actual rows to integer-0 through integer-323 in $dir
sh run_all.sh "$w" "$b" rows 3 1 "$dir" 0 324 > "$w/test-3-1"
python3 sites.py audit "$w"/ok-* "$w"/test-*
~~~

[X] At $3/1$ the first 3,300 primes strictly above two billion were accepted. For the short laptop checks the generator was split into two runs of 1,650, starting the second just above the last prime of the first, and the raw records were concatenated. The verifier used 2,000,000,011. The two sample runs took 29.22 and 27.51 CPU seconds, the reconstruction 8.19 seconds, and the exact verification about 7.6 seconds. The raw data occupied 175 MB and the rational table 30 MB. Maximum denominator lengths among the monomials were about 4,300 bits. The trace denominator had 46,311 bits. The row file used in the control had degree 53 with $k-3$ in zero-based slots 0, 7 and 335 and zero elsewhere. It tests the parser and specialization only. A separate 65,536-bit synthetic polynomial product and divisibility control took 2.2 seconds. No full-size actual row was available for timing.

[H] Start with 3,300 primes on this site. Probe 10,000–14,000 for larger denominators, as multiplying a degree-14,757 form by $b^{14757}$ can cost over 60,000 more bits. This is an estimate, with no assumed reconstruction bound. At 14,000 primes the raw buffer is 744 MB. Allow 4 GB per worker initially, fewer workers if memory pressure is high. At the measured sampler rate 343 sites with 10,000 primes each would cost about 16 core-hours just to sample. The unmeasured large-integer row tests and reading 324 files per site may dominate. Use separate row ranges if needed. Keep successful logs, accepted tables and a digest manifest of the exact input rows fixed for the entire proof. Delete raw files only after checking the corresponding table.

## [M, X] Partial content identification and a smaller-basis test

[X] [support.cpp](support.cpp) projects $X=0$ and the noncoordinate part of $n_6=0$ on the exact curve. The latter is
$$
 (3k-8)X^2+(-3k^2+5k+10)X+10k^2-20k .
$$
Its resultant against the moving polynomial has degree at most $2\cdot420+2\cdot324$. The program interpolates at 1,489 consecutive signed integers and checks two more, retaining homogeneous powers of the quadratic leading coefficient. The multiplicity-six group of $C(k,0)$ contains the quartic
$$
 4050k^4-17583k^3+27814k^2-18325k+3850 .
$$
The multiplicity-three group of the quadratic resultant is the nonic
$$
 276k^9-1812k^8+9561k^7-46140k^6+111855k^5-91755k^4-40014k^3+71923k^2-8444k+1500 .
$$
[M] Their product gives the entire exponent-one group at both primes. The exponent-six group contains $6k^2-7k-6$ at both. The other degree 49 is unresolved. [targets.py](targets.py) checks these comparisons. This projection calculation does not show that the rational determinant is divisible by any of the targets.

[M] One way to reduce determinant size would be to remove a common right factor of $A,B$. [stack.cpp](stack.cpp) tests this locally on the exported rows. Stack the two blocks vertically. Find a basis of the right kernel at the centre, make its free coordinates an identity block and substitute those columns divided by the local parameter. Each iteration removes exactly the nullity from the order of the maximal-minor gcd. The same computation on the square $A+17B$ is a comparison. At infinity the individual rows are reversed at their own degrees. Stop at full rank or report a trailing plus for an unfinished sequence.

| Point, mod 1,000,003 | Stacked length | Square length |
|---|---:|---:|
| 0 | 494 | 726 |
| Infinity | 234 | 356 |
| 1 | 120 | 204 |
| 2 | 33 | 54 |
| 3/2 | 163 | 250 |
| 5/6 | 36 | 72 |
| 5/3 | 7 | 10 |
| 356383, in the unresolved degree 49 | 0 | 6 |

[P, M] In this pilot the entire correction cannot be obtained by dividing out common right factors alone. This does not preclude another rational basis. [H] For the existing height data try the canonical coordinates and then rescale each row by one of its nonzero probe entries. [height.py](height.py) looks for large partial quotients and tests with withheld primes, so it can find short products of numerator and denominator even for very unequal lengths. It checks ratios within each row. If a ratio normalization stabilizes, use its nonzero reference entry on the whole row before CRT and clear denominators afterwards. This would require a corresponding change to the round-eight packer's pivot-one convention. No reduction of the actual heights has been demonstrated.

~~~sh
python3 height.py /absolute/path/to/probe-[0-9]*
~~~

## [P, X, H] Exact determinant test and its cost

[P] [det.cpp](det.cpp) has a discovery mode for the round-eight **modular** text exports. It interpolates $\det B$ and $\det(A-YB)$ at $17466$ sites with two unused controls each, and takes their gcd. Reject an accidental extra root by changing $Y$. [content.py](content.py) reconstructs the groups across primes, holding out the last and factoring over the rationals. This discovery version needs no pilot characteristic. Use distinct matching primes, including more if reconstruction fails.

~~~sh
"$w/det324" discover "$b/rows" 1000003 0 > "$w/discovery-1000003"
# Repeat at additional primes with each prime's own rows.
python3 content.py discover "$w"/discovery-* > "$w/factors"
~~~

[P] The proof mode reads **integer** rows. Check that $\det B$ is nonzero at one good prime and one site. For $Y=0,\ldots,324$ and distinct primes $17469<p<2^{28}$, recompute the full slice in $k$ modulo $p$. Verify degree at most 17,109, and divisibility by each proposed finite power $g^e$, with total degree 2,352. Check retention of the degrees and pairwise coprimality modulo the prime. The finite-factor file starts with the number of factors and then has exponent, length and coefficients in ascending order for each group. The degree check gives the 356 at infinity.

[P] Let $b$ be the sum of bit lengths of the absolute row sums of all coefficients in $A-YB$. The determinant has coefficient 1-norm at most $2^b$ by expansion. One pseudo-division step by $G=g^e$ increases this by a factor at most $\|G\|_1$, since the leading term cancels and the other coefficients contribute at most the norm of the tail. With $H=17465$ a bound for every integer pseudo-remainder coefficient is therefore
$$
 2^{b+E},\qquad E=\max_{g^e}(H-\deg G+1)e\lceil\log_2\|g\|_1\rceil .
$$
Reduction to zero modulo a prime coprime to the leading coefficient also kills the integer pseudo-remainder. Accumulate distinct prime moduli exceeding twice this bound separately for each slice. The audit checks all 325 slices and sufficient bit coverage. This proves all the required rational divisibilities and degree drops. Vandermonde interpolation in $Y$ and the primitive characteristic argument of round eight then give $17465-356-2352=14757$. Run against one fixed set of integer rows and one fixed factor file. Only collect stdout from successful checks. As for any distributed certificate, a summary log does not replace replay against the inputs.

~~~sh
"$w/det324" rank "$dir" 1000003 3
# One slice and prime, for specification only
"$w/det324" proof "$dir" "$p" "$Y" "$w/factors" > "$w/pass-$p-$Y"
python3 content.py verify "$w"/pass-*
~~~

[X] [controls.py](controls.py) tests the same code compiled at size four, including the two degree constraints, five slices, gcd reconstruction and rejection of a removed factor, a missing slice and inadequate CRT coverage. [M] At size 324, 250 determinants of the actual modular rows projected to about 95 CPU seconds for one slice at one prime, excluding reading and reducing large integer files.

[H] At 65,536 bits per primitive row coefficient, the row-sum bound alone is about 21 million bits. Even without pseudo-division growth, at 27 useful bits per prime and 325 slices, this is of order **770 core-years** at the measured rate. This deliberately conservative proof method is impractical. Discovery of the missing groups at a few primes is much cheaper. The current bottleneck is a short characteristic-zero certificate for the determinant cancellations, in addition to the unknown actual row heights. The stack test quantifies the part left by one natural compression.

## [M] Reproducing the pole pilot

The input characteristic array is the one used in round seven. For each sample the modular routine is inserted after the node and scale checks. Keep one numbered file per range. The rational fits use the first even number of samples below the count minus a control margin and check all samples. No fitted identity is invoked in a rational proof.

~~~sh
sh run_all.sh "$w" "$b" norms 3 3803 1
sh run_all.sh "$w" "$b" norms 3803 7753 2
sh run_all.sh "$w" "$b" norms 7753 11703 3
sh run_all.sh "$w" "$b" norms 11703 15603 4
sh run_all.sh "$w" "$b" norms 15603 19503 5
sh run_all.sh "$w" "$b" fit /tmp/rk7
~~~

[X] The 19,499 accepted sites took roughly 40 seconds per range locally. Use single-threaded workers under a 1 GB cap for these short jobs. [H] The full determinant and full row tests are separate targets and have not been run. For the determinant reference code one slice at a time uses a 23 MB modular array plus one row of large integers at a time. Allow 2 GB initially if timing it with actual lifted data.

