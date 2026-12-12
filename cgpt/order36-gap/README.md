# Classical order 36 in 147 explicit stages

**[P, I] There is a real algebraic explicit Runge–Kutta method of classical order exactly 36 with 147 stages.** The project's previous certified upper bound was 148. With its lower bound of 92, the interval for the minimum stage count is now **[92, 147]**. [Tableau](../../search/solutions/s147_p36_reduced_1.txt) · [Previous construction](../reduced33-38/README.md) · [Lower bounds](../../figures/lower_bounds.txt)

## The stage saved

The predictor is the same 71-stage dense-order-17 block as in the previous order-36 method, including all eleven marks. In the reflected correction block, start with the project's algebraic 39-stage order-18 seed and its endpoint. Use a physical predictor scale of 17/19 and correction scale of 23/25. The following counts include every appended stage.

| Correction stage type | Previous | Here |
|---|---:|---:|
| Seed and endpoint | 40 | 40 |
| Generic signed rows, degrees 11 through 16 | 1+2+3+4+5+7 | 1+2+3+4+5+6 |
| Degree-17 preparation rows | 7 | 7 |
| Base row and seven chain stages | 8 | 8 |
| **Total** | **77** | **76** |

[P, I] After six generic degree-16 rows, the common kernel of the available degree-16 moment functionals has dimension seven. Apply the variable-node preparation of the preceding construction at each of the seven levels. At level m, the constructor seeks a functional in the span of 2m prescribed rows. It first imposes m integration equations. With bases for the remaining combinations and the preceding kernel, the multiplication equations are a square pencil L−xR of size m. A sign change of its determinant brackets a real node. A cofactor gives the required functional, and the program certifies a nonzero coefficient on its distinguished row. The seven isolating computations and their chosen roots are recorded in the replay. They establish existence of the successive algebraic nodes over the preceding fields. [Constructor](../reduced33-38/reduce.py) · [Interval pencil test](../reduced33-38/pencil.py)

[P] These preparations give the seven integration predecessors for the correction chain. The chain recurrence supplies the multiplication predecessors. As in the previous proof, full top-degree rank supplies the coefficient functionals. The terminal row has full support and the reflected abscissas are separated from the marks. The project's endpoint correction theorem then yields classical order at least 17+17+2=36 for smooth nonlinear systems. The degree-37 bush separates the next order. [Correction theorem](../../realization/nonlinear/build/NOTES.md) · [Predictor and chain proof](../reduced33-38/README.md)

## Checks

[I] The preparation runs at 5,000 binary fractional bits and rounds each enclosure outward to 2,600 bits for the join. For every exported coefficient the verified error divided by the larger of one and the magnitude of the exact coefficient is below \(4\times10^{-100}\). The normalized bush defect \(37 b^T c^{36}-1\) lies between \(-731062271549426401/10^{24}\) and \(-731062271549426399/10^{24}\). A separate rational evaluation on the printed decimals also lands inside this interval.

[N] The largest coefficients have magnitudes about \(4.19\times10^{33}\) in A and \(7.84\times10^{23}\) in b. The construction is primarily of interest for the stage-count bound. The replay includes separate high-precision Taylor-series tests on three nonlinear systems.

Run from the project root:

```sh
sh cgpt/order36-gap/run.sh
```

The script regenerates the seed, verifies reflection, builds both blocks, compares the resulting tableau byte for byte, and performs the bush and nonlinear series checks. It uses the project's single-threaded per-process limits. [Replay script](run.sh) · [Full log](replay.log)
