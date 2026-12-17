"""Order-9 attainment (part att9): Moenius's 13-stage method of order 9.

Usage:
    python3 -I gen9.py spec OUT.lean     write RKShort/Attain/Spec9.lean (refuses to overwrite)
    python3 -I gen9.py points            the real points of the tower (numerical [N], mpmath) and their match
                                         with data/moenius13_order9_16_embeddings.json; exact checks [X] of the
                                         interval used in Spec9 (sign change of F, a positive lower bound of
                                         D = P1^2 + 4 P0, exactly one real root of F in the interval by Sturm)

Source: data/moenius13_order9_tower.json (M. Moenius, doi:10.5281/zenodo.23874041, CC BY 4.0; the file
results/sigma_rur_inner1_tower.json of its ancillary data). Ring Q[t, y]/(F(t), y^2 - P1(t) y - P0(t)), deg F = 8;
the free coordinates are u(t) + v(t) y (field tower.uv, coefficient lists, constant first), the fixed ones rational
(system.fixed); coordinates not listed are 0. Every coefficient is written into the Lean file by this program, from
the JSON strings, never by hand. Fail fast: any inconsistency raises.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
SRC = os.path.join(ROOT, 'data', 'moenius13_order9_tower.json')
EMB = os.path.join(ROOT, 'data', 'moenius13_order9_16_embeddings.json')

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)

# The real point stated in Spec9 (target (b)): the root of F in [LO, HI] and the larger root y of the quadratic.
LO, HI = Fr(1892, 10000), Fr(1893, 10000)


def load():
    d = json.load(open(SRC))
    sysd, tw = d['system'], d['tower']
    s = sysd['s']
    if s != 13 or sysd['p'] != 9:
        raise ValueError('unexpected s, p')
    F = [Fr(x) for x in tw['F']]
    P0 = [Fr(x) for x in tw['P0']]
    P1 = [Fr(x) for x in tw['P1']]
    if len(F) != 9 or F[-1] == 0 or any(c.denominator != 1 for c in F):
        raise ValueError('F is not an integer polynomial of degree 8')
    ent = {}
    for key, val in sysd['fixed'].items():
        ent[key] = ('fixed', Fr(val))
    for key in sysd['free']:
        if key in ent:
            raise ValueError('coordinate both fixed and free: ' + key)
        u, v = tw['uv'][key]
        ent[key] = ('free', [Fr(c) for c in u], [Fr(c) for c in v])
    want = ['a%d,%d' % (i, j) for i in range(2, s + 1) for j in range(1, i)] + ['b%d' % i for i in range(1, s + 1)]
    extra = [k for k in ent if k not in want]
    if extra:
        raise ValueError('unexpected coordinates %s' % extra)
    return d, s, F, P0, P1, ent


def lean_q(c):
    """a rational literal (expected type ℚ)"""
    if c.denominator == 1:
        return str(c.numerator)
    return '%d/%d' % (c.numerator, c.denominator)


def lean_list(cs):
    return '[' + ', '.join(lean_q(c) for c in cs) + ']'


def lean_real(c):
    """a rational literal of type ℝ"""
    if c.denominator == 1:
        return str(c.numerator) if c.numerator >= 0 else '(%d)' % c.numerator
    return '(%d/%d)' % (c.numerator, c.denominator)


def entry(ent, key):
    if key not in ent:
        return '0'
    e = ent[key]
    if e[0] == 'fixed':
        return lean_real(e[1])
    return 'moeniusPoly %s θ + moeniusPoly %s θ * y' % (lean_list(e[1]), lean_list(e[2]))


def write_spec(out):
    d, s, F, P0, P1, ent = load()
    md5 = hashlib.md5(open(SRC, 'rb').read()).hexdigest()
    rows = []
    for i in range(1, s + 1):
        rows.append(', '.join(entry(ent, 'a%d,%d' % (i, j)) if j < i else '0' for j in range(1, s + 1)))
    bs = [entry(ent, 'b%d' % i) for i in range(1, s + 1)]
    nfree = sum(1 for e in ent.values() if e[0] == 'free')
    nfix = sum(1 for e in ent.values() if e[0] == 'fixed')
    o = []
    o.append('import Mathlib')
    o.append('import RKShort.Attain.Spec\n')
    o.append('/-!')
    o.append("# Attainment of the stage bound at order 9: Moenius's 13-stage method (statements, part att9)\n")
    o.append('Written by `lean/notes/short/attain/gen9.py` (every coefficient comes from the data file by program).\n')
    o.append('Source: M. Moenius, *An explicit 13-stage Runge–Kutta method of order 9 with exact algebraic coefficients*,')
    o.append('Zenodo, doi:10.5281/zenodo.23874041 (CC BY 4.0), file `results/sigma_rur_inner1_tower.json` of its ancillary')
    o.append('data, stored as `data/moenius13_order9_tower.json` (md5 %s).\n' % md5)
    o.append('The coefficients lie in the algebra `ℚ[t, y]/(F(t), y² − P₁(t) y − P₀(t))` with `deg F = 8`: each of the')
    o.append('%d free coordinates is `u(t) + v(t) y` (field `tower.uv`), %d coordinates are fixed rationals' % (nfree, nfix))
    o.append('(`system.fixed`), and the coordinates not listed are 0. Here `t` is the abscissa `c₃` and `y` is `c₁₂`.')
    o.append('`F` has 8 real roots and the discriminant `P₁² + 4P₀` is positive at each, so the algebra has 16 real points')
    o.append('(numerical; `gen9.py points`).\n')
    o.append('* `moeniusPoly [c₀, …, c_n] θ = c₀ + c₁ θ + ⋯ + c_n θⁿ` (rational coefficients).')
    o.append('* `moeniusF`, `moeniusP0`, `moeniusP1`: the tower polynomials (`F` with its integer coefficients as given).')
    o.append('* `moenius9A θ y`, `moenius9b θ y`: the tableau at a point `(θ, y)`.')
    o.append('* Targets: `Order9Statement` (order 9 at every real point of the algebra), `Point9Statement` (the real')
    o.append('  point with `θ ∈ [0.1892, 0.1893]` and `y` the larger root of the quadratic exists), `Least9Statement`.')
    o.append('-/\n')
    o.append('namespace RKShort.Attain\n')
    o.append('noncomputable section\n')
    o.append('/-- `moeniusPoly [c₀, c₁, …, c_n] θ = c₀ + θ (c₁ + θ (⋯ + θ c_n))`, i.e. `∑ₖ cₖ θᵏ`. -/')
    o.append('def moeniusPoly : List ℚ → ℝ → ℝ')
    o.append('  | [], _ => 0')
    o.append('  | c :: cs, θ => (c : ℝ) + θ * moeniusPoly cs θ\n')
    o.append("/-- Moenius's `F` (`tower.F`, ascending, integer coefficients), degree 8. -/")
    o.append('def moeniusF (θ : ℝ) : ℝ := moeniusPoly %s θ\n' % lean_list(F))
    o.append('/-- `P₀` (`tower.P0`, ascending). -/')
    o.append('def moeniusP0 (θ : ℝ) : ℝ := moeniusPoly %s θ\n' % lean_list(P0))
    o.append('/-- `P₁` (`tower.P1`, ascending). -/')
    o.append('def moeniusP1 (θ : ℝ) : ℝ := moeniusPoly %s θ\n' % lean_list(P1))
    o.append("/-- Coefficient matrix `A` of Moenius's 13-stage method of order 9 at the point `(θ, y)` (`θ = c₃`,")
    o.append('`y = c₁₂`). Entry `(i, j)` is the coordinate `a{i+1},{j+1}` of the data file. -/')
    o.append('def moenius9A (θ y : ℝ) : Matrix (Fin 13) (Fin 13) ℝ := !![')
    o.append(';\n'.join('  ' + r for r in rows) + ']\n')
    o.append('/-- Weights `b` of the same method (coordinates `b1`, …, `b13`). -/')
    o.append('def moenius9b (θ y : ℝ) : Fin 13 → ℝ := ![%s]\n' % ',\n  '.join(bs))
    o.append('/-- **Target (a).** At every real point `(θ, y)` of the algebra (`F(θ) = 0`, `y² = P₁(θ) y + P₀(θ)`) the')
    o.append('tableau is explicit and satisfies every rooted-tree order condition through order 9. -/')
    o.append('def Order9Statement : Prop :=')
    o.append('  ∀ θ y : ℝ, moeniusF θ = 0 → y ^ 2 = moeniusP1 θ * y + moeniusP0 θ →')
    o.append('    OrderStatement 9 (moenius9A θ y) (moenius9b θ y)\n')
    o.append('/-- **Target (b).** The real point with `θ` the root of `F` in `[%s, %s]` and `y` the larger root of' % (lean_q(LO), lean_q(HI)))
    o.append('`y² = P₁(θ) y + P₀(θ)` exists (embedding 4 of `data/moenius13_order9_16_embeddings.json`;')
    o.append('`θ ≈ 0.189203`, `y ≈ 0.683966`). -/')
    o.append('def Point9Statement : Prop :=')
    o.append('  ∃ θ y : ℝ, θ ∈ Set.Icc (%s : ℝ) (%s) ∧ moeniusF θ = 0 ∧' % (lean_q(LO), lean_q(HI)))
    o.append('    y ^ 2 = moeniusP1 θ * y + moeniusP0 θ ∧ moeniusP1 θ < 2 * y\n')
    o.append('/-- **Target (c).** The fewest stages of an explicit real method of order 9 is 13. -/')
    o.append('def Least9Statement : Prop := IsLeast (RealStages 9) 13\n')
    o.append('end\n')
    o.append('end RKShort.Attain')
    with open(out, 'x') as f:
        f.write('\n'.join(o) + '\n')
    print('written', out, os.path.getsize(out), 'bytes')


# ---------------------------------------------------------------------------------------------------------------
# Real points
# ---------------------------------------------------------------------------------------------------------------

def peval(c, t):
    r = 0
    for a in reversed(c):
        r = r * t + a
    return r


def pderiv(c):
    return [k * c[k] for k in range(1, len(c))]


def prem(a, b):
    a = list(a)
    while len(a) >= len(b) and any(a):
        q = a[-1] / b[-1]
        sh = len(a) - len(b)
        for i, bc in enumerate(b):
            a[sh + i] -= q * bc
        a.pop()
        while a and a[-1] == 0:
            a.pop()
    return a


def sturm_count(p, lo, hi):
    """number of distinct real roots of p in (lo, hi] (Sturm), exact"""
    seq = [p, pderiv(p)]
    while True:
        r = prem(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-c for c in r])

    def changes(x):
        vals = [peval(q, x) for q in seq]
        vals = [v for v in vals if v != 0]
        return sum(1 for u, v in zip(vals, vals[1:]) if (u < 0) != (v < 0))
    return changes(lo) - changes(hi)


def term_lb(c, lo, hi):
    """termwise lower bound of c(t) for 0 <= lo <= t <= hi"""
    return sum(a * (lo ** k if a >= 0 else hi ** k) for k, a in enumerate(c))


def points():
    import mpmath as mp
    mp.mp.dps = 120
    d, s, F, P0, P1, ent = load()

    def mpq(a):
        return mp.mpf(a.numerator) / a.denominator

    def ev(c, t):
        r = mp.mpf(0)
        for a in reversed(c):
            r = r * t + mpq(a)
        return r
    roots = mp.polyroots([mpq(c) for c in reversed(F)], maxsteps=500, extraprec=800)
    real = sorted(r.real for r in roots if abs(r.imag) < mp.mpf(10) ** -60)
    print('[N] real roots of F: %d of 8' % len(real))
    nreal_exact = sturm_count(F, Fr(-10 ** 6), Fr(10 ** 6))
    print('[X] Sturm: distinct real roots of F in (-1e6, 1e6]: %d' % nreal_exact)
    emb = json.load(open(EMB))['embeddings']
    keys = [k for k, e in ent.items() if e[0] == 'free']

    def val(key, t, y):
        e = ent[key]
        return ev(e[1], t) + ev(e[2], t) * y
    print('[N] the 16 real points (t = c3, y = c12) and the embedding of %s that matches all 77 free coordinates:'
          % os.path.relpath(EMB, ROOT))
    for t in real:
        D = ev(P1, t) ** 2 + 4 * ev(P0, t)
        for sg in (-1, 1):
            y = (ev(P1, t) + sg * mp.sqrt(D)) / 2
            errs = []
            for e in emb:
                errs.append((max(abs(val(k, t, y) - mp.mpf(e['coefficients'][k])) for k in keys), e['index']))
            errs.sort()
            c3 = val('a3,1', t, y) + val('a3,2', t, y)
            c12 = sum(val('a12,%d' % j, t, y) if ent.get('a12,%d' % j, ('fixed', 0))[0] == 'free'
                      else mpq(Fr(ent.get('a12,%d' % j, ('fixed', Fr(0)))[1])) for j in range(1, 12))
            print('  t = %s  y = %s (%s root)  D = %s  |c3 - t| = %.0e  |c12 - y| = %.0e  embedding %d '
                  '(max diff %.0e; next best %.0e)' % (mp.nstr(t, 15), mp.nstr(y, 15), 'larger' if sg > 0 else
                                                     'smaller', mp.nstr(D, 6), float(abs(c3 - t)),
                                                     float(abs(c12 - y)), errs[0][1], float(errs[0][0]),
                                                     float(errs[1][0])))
    # exact checks of the interval of Point9Statement
    fl, fh = peval(F, LO), peval(F, HI)
    print('[X] interval [%s, %s]: sign F(lo) = %d, sign F(hi) = %d; distinct roots of F in (lo, hi]: %d'
          % (LO, HI, (fl > 0) - (fl < 0), (fh > 0) - (fh < 0), sturm_count(F, LO, HI)))
    Dq = [Fr(0)] * 15
    for i, a in enumerate(P1):
        for j, b in enumerate(P1):
            Dq[i + j] += a * b
    for i, a in enumerate(P0):
        Dq[i] += 4 * a
    lb = term_lb(Dq, LO, HI)
    print('[X] termwise lower bound of D = P1^2 + 4 P0 on the interval: %.3e (%s)'
          % (float(lb), 'positive' if lb > 0 else 'not positive; bisecting'))
    if not (fl * fh < 0 and sturm_count(F, LO, HI) == 1):
        raise SystemExit('interval check failed')
    lo, hi, k = LO, HI, 0
    while term_lb(Dq, lo, hi) <= 0:
        mid = (lo + hi) / 2
        if peval(F, lo) * peval(F, mid) <= 0:
            hi = mid
        else:
            lo = mid
        k += 1
        if k > 400:
            raise SystemExit('no positive termwise bound of D found')
    print('[X] after %d bisections: F changes sign on [lo, hi] (width %.1e) inside the interval, and the termwise '
          'lower bound of D there is %.3e > 0' % (k, float(hi - lo), float(term_lb(Dq, lo, hi))))


def main():
    if len(sys.argv) >= 2 and sys.argv[1] == 'spec' and len(sys.argv) == 3:
        write_spec(sys.argv[2])
    elif len(sys.argv) == 2 and sys.argv[1] == 'points':
        points()
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
