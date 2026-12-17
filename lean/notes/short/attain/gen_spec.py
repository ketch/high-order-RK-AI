"""Write lean/RKShort/Attain/Spec.lean: the explicit real tableaux of orders 5, 6, 7, 8 (entries converted from the
input files by program, never typed by hand) and the target statements.

Usage (from this folder): python3 -I gen_spec.py OUT.lean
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
     "the 6-stage order-5 tableau `erk5` in figures/structure/rkstruct.py (labeled 'Butcher' there; attribution not "
     "checked against a primary source): `_classical(\"erk5\")` (lines 113–116), via "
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
* Explicit tableaux: `erk5` of `figures/structure/rkstruct.py` (6, 5; attribution not checked), Butcher's (7, 6), F4 of rk79-structure (9, 7), Cooper–Verner (11, 8) with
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


def main():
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
