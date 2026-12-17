"""Write lean/RKShort/Attain/Spec.lean: the explicit real tableaux of orders 5, 6, 7, 8 (entries converted from the
input files by program, never typed by hand) and the target statements.

Usage (from this folder): python3 -I gen_spec.py OUT.lean
       python3 -I gen_spec.py --stepanov10 OUT.lean   (writes Spec10.lean: Stepanov's 15-stage method of order 10,
                                                      in his basis, from data/stepanov15_order10.txt; part att10)
"""
import hashlib
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_cert as G  # noqa: E402

ROOT = os.path.normpath(os.path.join(G.HERE, '..', '..', '..', '..'))

TABS = [
    # (name, input file relative to ROOT, order, stages, docstring source text)
    ('erk5', 'lean/notes/short/attain/erk5.txt', 5, 6,
     "the member gamma = 1/4, sigma = 1/32 of the 6-stage order-5 family of J. D. Lawson (SIAM J. Numer. Anal. 3 "
     "(1966) 593–597), as given by Ruuth and Spiteri (SIAM J. Numer. Anal. 42 (2004), eq. (2.4)); `erk5` in "
     "figures/structure/rkstruct.py: `_classical(\"erk5\")` (lines 113–116), via "
     "`lean/notes/short/attain/erk5.txt` (written by `mk_rkstruct_inputs.py`)"),
    ('butcher6', 'lean/notes/short/attain/erk6.txt', 6, 7,
     "Butcher's 7-stage method of order 6: `figures/structure/rkstruct.py`, `_classical(\"erk6\")` (lines 117–120), "
     "via `lean/notes/short/attain/erk6.txt` (written by `mk_rkstruct_inputs.py`)"),
    ('rk79F4', 'data/rk79_F4_order7.txt', 7, 9,
     "F4 of github.com/Shonanu/rk79-structure, commit ef605e6a, Apache-2.0, via data/rk79_F4_order7.txt"),
    ('cooperVerner8', 'lean/notes/short/attain/erk8.txt', 8, 11,
     "Cooper and Verner's 11-stage method of order 8 (1972), entries `u + v √21`: `figures/structure/rkstruct.py`, "
     "`_classical` default branch (lines 121–134), via `lean/notes/short/attain/erk8.txt` (written by "
     "`mk_rkstruct_inputs.py`, with `w = √21`)"),
]


def fq(x):
    x = Fraction(x)
    n, d = x.numerator, x.denominator
    return str(n) if d == 1 else '%d/%d' % (n, d)


def real_entry(ar, x, theta):
    if ar.level == 0:
        return fq(x)
    u, v = x
    if v == 0:
        return fq(u)
    tv = ('%s * %s' % (fq(v), theta)) if v not in (1, -1) else (theta if v == 1 else '-' + theta)
    if u == 0:
        return tv
    if v < 0:
        av = -v
        return '%s - %s' % (fq(u), ('%s * %s' % (fq(av), theta)) if av != 1 else theta)
    return '%s + %s' % (fq(u), tv)


def block(name, rel, P, n, doc):
    path = os.path.join(ROOT, rel)
    T = G.tabio.read_tableau(path)
    levels, conv, rels = G.build_arith(T)
    ar = levels[-1]
    s = T.s
    assert s == n, (name, s, n)
    if ar.level > 1:
        raise ValueError('only Q and Q(sqrt d) are written as real matrices')
    theta = None
    if ar.level == 1:
        d, e = rels[0]
        assert e == 0 and d > 0 and d.denominator == 1
        theta = 'Real.sqrt %d' % d.numerator
    A = [[conv(T.A[i][j]) for j in range(s)] for i in range(s)]
    b = [conv(T.b[i]) for i in range(s)]
    md5 = hashlib.md5(open(path, 'rb').read()).hexdigest()
    datalines = [no for no, ln in enumerate(open(path).read().splitlines(), 1)
                 if ln.strip() and not ln.strip().startswith('#')]
    rows = ['  ' + ', '.join(real_entry(ar, x, theta) for x in row) for row in A]
    out = []
    out.append('/-- Coefficient matrix `A` of the %d-stage method of order %d `%s`.\nSource: %s (data lines %d–%d of '
               'the input file, md5 %s).\nEntries written by `lean/notes/short/attain/gen_spec.py` from the input '
               'file. -/' % (s, P, name, doc, datalines[0], datalines[-1], md5))
    out.append('def %sA : Matrix (Fin %d) (Fin %d) ℝ := !![' % (name, s, s))
    out.append(';\n'.join(rows) + ']')
    out.append('')
    out.append('/-- Weights `b` of `%s` (same source as `%sA`). -/' % (name, name))
    out.append('def %sb : Fin %d → ℝ := ![%s]' % (name, s, ', '.join(real_entry(ar, x, theta) for x in b)))
    out.append('')
    return '\n'.join(out)


HEAD = '''import Mathlib
import RKBound.Matrix

/-!
# Attainment of the stage bounds of orders 5–8: statements (part att)

Written by `lean/notes/short/attain/gen_spec.py` (the tableau entries come from the input files by program).

* `RealStages p`: the numbers of stages of explicit real Runge–Kutta methods (strictly lower triangular `M`)
  satisfying every rooted-tree order condition through order `p` (`RK.MHasOrder`).
* Explicit tableaux: Lawson's (6, 5) (member gamma = 1/4, sigma = 1/32 of his family, as given by Ruuth and Spiteri; `erk5` of `figures/structure/rkstruct.py`), Butcher's (7, 6), F4 of rk79-structure (9, 7), Cooper–Verner (11, 8) with
  `Real.sqrt 21`.
* Targets: `OrderStatement p M b` (`StrictLower` and `MHasOrder`) for each tableau, and
  `IsLeast (RealStages p) n` for `(p, n) = (5, 6), (6, 7), (7, 9), (8, 11)`.
-/

namespace RKShort.Attain

noncomputable section

/-- Stage numbers of explicit real Runge–Kutta methods of order (at least) `p`, all rooted trees. -/
def RealStages (p : ℕ) : Set ℕ :=
  {s | ∃ (M : Matrix (Fin s) (Fin s) ℝ) (b : Fin s → ℝ), RK.StrictLower M ∧ RK.MHasOrder M b p}

/-- The tableau `(M, b)` is explicit and has order (at least) `p`, all rooted trees. -/
def OrderStatement {s : ℕ} (p : ℕ) (M : Matrix (Fin s) (Fin s) ℝ) (b : Fin s → ℝ) : Prop :=
  RK.StrictLower M ∧ RK.MHasOrder M b p

'''


# ---------------------------------------------------------------------------------------------------------------
# Order 10: Stepanov's 15-stage method (part att10), written in Stepanov's basis
# ---------------------------------------------------------------------------------------------------------------

STEP_SRC = 'data/stepanov15_order10.txt'
STEP_CERT_INPUT = 'lean/notes/short/attain/stepanov.txt'
STEP_S = 15


def read_stepanov(path, s=STEP_S):
    """rows of 9 integers: coefficients of (1, √3, √7, √21, α, β, √7α, √7β) and a positive denominator, in the
    order c (s rows), b (s rows), strict lower part of A row by row (rkstruct.py read_file)"""
    rows = []
    for no, ln in enumerate(open(path).read().splitlines(), 1):
        t = ln.split()
        if not t or t[0].startswith('#'):
            continue
        if len(t) != 9:
            raise ValueError('line %d: %d fields, expected 9' % (no, len(t)))
        x = [int(v) for v in t]
        if x[8] <= 0:
            raise ValueError('line %d: denominator %d' % (no, x[8]))
        rows.append((no, x))
    if len(rows) != 2 * s + s * (s - 1) // 2:
        raise ValueError('%d data rows, expected %d' % (len(rows), 2 * s + s * (s - 1) // 2))
    b = rows[s:2 * s]
    A, k = {}, 2 * s
    for i in range(s):
        for j in range(i):
            A[i, j] = rows[k]
            k += 1
    return A, b, rows


def step_tower(x):
    """Stepanov's (x1..x8)/d in the tower Q(r3)(r7)(al), element ((a + b r3) + (c + d r3) r7) + ((e + f r3) +
    (g + h r3) r7) al, with √21 = r3 r7 and β = r3 r7 al (7 - 2 r7)/21 = r3 al (r7 - 2)/3, √7 β = r3 al (7 - 2 r7)/3;
    mirror of `att10_toTower` (Main10.lean)"""
    d = Fraction(x[8])
    return (((Fraction(x[0]) / d, Fraction(x[1]) / d), (Fraction(x[2]) / d, Fraction(x[3]) / d)),
            ((Fraction(x[4]) / d, Fraction(7 * x[7] - 2 * x[5]) / (3 * d)),
             (Fraction(x[6]) / d, Fraction(x[5] - 2 * x[7]) / (3 * d))))


def step_entry(x):
    return 'stepEntry ' + ' '.join(str(v) if v >= 0 else '(%d)' % v for v in x)


def stepanov_crosscheck(A, b):
    """the tower form of every entry equals the entry of the certificate input (spancheck tower file), as read by
    gen_cert.build_arith; and the tower relations are r3^2 = 3, r7^2 = 7, al^2 = 1/3 + 2/21 r7 (fail fast)"""
    T = G.tabio.read_tableau(os.path.join(ROOT, STEP_CERT_INPUT))
    levels, conv, rels = G.build_arith(T)
    assert T.s == STEP_S and len(levels) == 4
    F = Fraction
    assert rels[0] == (F(3), F(0)), rels[0]
    assert rels[1] == ((F(7), F(0)), (F(0), F(0))), rels[1]
    assert rels[2] == (((F(1, 3), F(0)), (F(2, 21), F(0))), ((F(0), F(0)), (F(0), F(0)))), rels[2]
    zero = levels[3].zero
    n = 0
    for i in range(STEP_S):
        for j in range(STEP_S):
            ce = conv(T.A[i][j])
            if j < i:
                assert step_tower(A[i, j][1]) == ce, ('A', i + 1, j + 1)
            else:
                assert ce == zero, ('A', i + 1, j + 1)
            n += 1
    for i in range(STEP_S):
        assert step_tower(b[i][1]) == conv(T.b[i]), ('b', i + 1)
        n += 1
    print('cross-check: %d entries of %s equal the tower entries of %s' % (n, STEP_SRC, STEP_CERT_INPUT))


STEP_HEAD = '''import Mathlib
import RKShort.Attain.Spec

/-!
# Attainment of the stage bound of order 10: statements (part att10)

Written by `lean/notes/short/attain/gen_spec.py --stepanov10` (the tableau entries come from the data file by
program).

* `stepAlpha = √((7 + 2√7)/21)`, `stepBeta = √((7 - 2√7)/21)` (`Real.sqrt`): Stepanov's `α`, `β` (Stepanov 2025,
  Sec. 5: the interior nodes of the 6-point Lobatto rule are `(1 ∓ α)/2`, `(1 ∓ β)/2`).
* `stepEntry x₁ … x₈ d = (x₁ + x₂ √3 + x₃ √7 + x₄ √21 + x₅ α + x₆ β + x₇ √7 α + x₈ √7 β) / d`: an element of
  `ℚ(α, β)` in Stepanov's basis, with his integer coefficients and denominator.
* `stepanov10A`, `stepanov10b`: Stepanov's 15-stage explicit method of order 10 (M. Stepanov, "On Runge–Kutta
  methods of order 10", Electron. Trans. Numer. Anal. 63 (2025) 609–626, doi:10.1553/etna_vol63s609, Sec. 5; data
  doi:10.5281/zenodo.15429897, CC0), from `%s`. The data file
  also lists the nodes `c` (its first 15 rows); they are not used (`RK.MHasOrder` is the autonomous form, `c = A𝟙`
  is never read).
* Targets: `stepanov10Statement := OrderStatement 10 stepanov10A stepanov10b` and
  `Least10Statement := IsLeast (RealStages 10) 15` (`OrderStatement`, `RealStages` from `Spec.lean`).
-/

namespace RKShort.Attain

noncomputable section

/-- Stepanov's `α = √((7 + 2√7)/21)` (Stepanov 2025, Sec. 5). -/
def stepAlpha : ℝ := Real.sqrt ((7 + 2 * Real.sqrt 7) / 21)

/-- Stepanov's `β = √((7 - 2√7)/21)` (Stepanov 2025, Sec. 5). -/
def stepBeta : ℝ := Real.sqrt ((7 - 2 * Real.sqrt 7) / 21)

/-- The element `(x₁ + x₂ √3 + x₃ √7 + x₄ √21 + x₅ α + x₆ β + x₇ √7 α + x₈ √7 β) / d` of `ℚ(α, β)`, written in
Stepanov's basis `(1, √3, √7, √21, α, β, √7 α, √7 β)` (Stepanov 2025, Sec. 5). -/
def stepEntry (x₁ x₂ x₃ x₄ x₅ x₆ x₇ x₈ : ℤ) (d : ℕ) : ℝ :=
  (x₁ + x₂ * Real.sqrt 3 + x₃ * Real.sqrt 7 + x₄ * Real.sqrt 21 + x₅ * stepAlpha + x₆ * stepBeta
    + x₇ * (Real.sqrt 7 * stepAlpha) + x₈ * (Real.sqrt 7 * stepBeta)) / d
'''


def stepanov_spec(out):
    path = os.path.join(ROOT, STEP_SRC)
    A, b, rows = read_stepanov(path)
    stepanov_crosscheck(A, b)
    s = STEP_S
    md5 = hashlib.md5(open(path, 'rb').read()).hexdigest()
    parts = [STEP_HEAD % STEP_SRC]
    lines = []
    for i in range(s):
        for j in range(s):
            sep = ',' if j < s - 1 else (';' if i < s - 1 else ']')
            if j < i:
                no, x = A[i, j]
                lines.append('    %s%s  -- a(%d,%d), data line %d' % (step_entry(x), sep, i + 1, j + 1, no))
            else:
                lines.append('    0%s  -- a(%d,%d)' % (sep, i + 1, j + 1))
    parts.append('/-- Coefficient matrix `A` of Stepanov\'s 15-stage method of order 10.\nSource: M. Stepanov (2025), '
                 'data doi:10.5281/zenodo.15429897 (CC0), via `%s` (md5 %s): data lines %d–%d (the strict lower part of '
                 '`A`, row by row), each line the coefficients of Stepanov\'s basis and a denominator (`stepEntry`); '
                 'the entries on and above the diagonal are 0.\nEntries written by '
                 '`lean/notes/short/attain/gen_spec.py --stepanov10` from the data file. -/'
                 % (STEP_SRC, md5, rows[2 * s][0], rows[-1][0]))
    parts.append('def stepanov10A : Matrix (Fin 15) (Fin 15) ℝ := !![\n' + '\n'.join(lines) + '\n')
    bents = []
    for i in range(s):
        no, x = b[i]
        bents.append('    %s%s  -- b(%d), data line %d' % (step_entry(x), ',' if i < s - 1 else ']', i + 1, no))
    parts.append('/-- Weights `b` of Stepanov\'s method: data lines %d–%d of `%s` (same source as '
                 '`stepanov10A`). -/' % (b[0][0], b[-1][0], STEP_SRC))
    parts.append('def stepanov10b : Fin 15 → ℝ := ![\n' + '\n'.join(bents) + '\n')
    parts.append('/-! ## Targets -/\n')
    parts.append('/-- `stepanov10A`, `stepanov10b` is explicit and has order 10. -/')
    parts.append('def stepanov10Statement : Prop := OrderStatement 10 stepanov10A stepanov10b\n')
    parts.append('/-- The fewest stages of an explicit real method of order 10 is 15. -/')
    parts.append('def Least10Statement : Prop := IsLeast (RealStages 10) 15\n')
    parts.append('end\n\nend RKShort.Attain')
    with open(out, 'x') as f:
        f.write('\n'.join(parts) + '\n')
    print('written', out)


def main():
    if sys.argv[1] == '--stepanov10':
        stepanov_spec(sys.argv[2])
        return
    out = sys.argv[1]
    parts = [HEAD]
    for name, rel, P, n, doc in TABS:
        parts.append(block(name, rel, P, n, doc))
    parts.append('/-! ## Targets -/\n')
    for name, rel, P, n, doc in TABS:
        parts.append('/-- `%sA`, `%sb` is explicit and has order %d. -/' % (name, name, P))
        parts.append('def %sStatement : Prop := OrderStatement %d %sA %sb\n' % (name, P, name, name))
    for name, rel, P, n, doc in TABS:
        parts.append('/-- The fewest stages of an explicit real method of order %d is %d. -/' % (P, n))
        parts.append('def Least%dStatement : Prop := IsLeast (RealStages %d) %d\n' % (P, P, n))
    parts.append('end\n\nend RKShort.Attain')
    with open(out, 'x') as f:
        f.write('\n'.join(parts) + '\n')
    print('written', out)


if __name__ == '__main__':
    main()
