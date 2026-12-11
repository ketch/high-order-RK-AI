# Checker B: the opening d_4 = 3 in the row model (actual systems modulo Q, repeated nodes allowed).
#  (a) coordinated construction: stage 3 has functional f -> int_0^y (y-s) f(s) ds, stages 4 and 5 have node y;
#  (b) generic choices, all node coincidence patterns for stages 2..5 with the forced orders 1, 2, 3, 4;
#  (c) variant: a stage between 4 and 5 whose functional is already available (no new functional; "useless"),
#      then stage 5 with node c_4, all other choices generic.
import random, itertools
from engine import System, Q, inv, rand_comb, rank

k = 4


def useful(S, nu, H):
    """nu (values on t^0..t^H) not in the span of functionals of rows of order H."""
    M = S.functionals(H)
    return rank(M + [nu], H + 1) > rank(M, H + 1) if M else any(nu)


def generic_move(S, y, H, rng, want_useful=True):
    B = S.legal_nus(y, H)
    if not B:
        return None
    nu = rand_comb(B, H + 1, rng)
    if want_useful and not useful(S, nu, H):
        return None
    return nu


def finish(S, rng, maxstages=12):
    """Add generic order-k stages with fresh nodes until admissible at k (all stages useful)."""
    from engine import rref
    while S.n() < maxstages:
        if len(rref(S.functionals(k), k + 1)[0]) == k + 1:
            break
        y = rng.randrange(1, Q)
        nu = generic_move(S, y, k, rng)
        if nu is None:
            return False
        assert S.add_stage(y, k, nu, rng)
    return True


def report(S, label):
    adm, dF, dE = S.verify(k)
    nM = len(S.functionals(k))
    from engine import rref
    nM = len(rref(S.functionals(k), k + 1)[0])
    print(f"{label}: n {S.n()}, admissible at {k}: {adm}, dim F_j {dF}, dim E_j {dE}, "
          f"functionals of order-{k} rows span dim {nM}, nodes repeated: "
          f"{S.n() - len(set(S.c))}", flush=True)
    return adm, dF, dE


rng = random.Random(7)

# (a) coordinated construction
S = System(k)
assert S.add_stage(0, k, [1] + [0] * k, rng)
x2 = rng.randrange(1, Q); nu = generic_move(S, x2, 1, rng); assert nu and S.add_stage(x2, 1, nu, rng)
y = rng.randrange(1, Q)
x3 = rng.randrange(1, Q)
# nu_3(t^i) = int_0^y (y-s) s^i ds = y^{i+2}/((i+1)(i+2))
nu3 = [pow(y, i + 2, Q) * inv((i + 1) * (i + 2)) % Q for i in range(3)]
assert useful(S, nu3, 2)
assert S.add_stage(x3, 2, nu3, rng)
nu = generic_move(S, y, 3, rng); assert nu and S.add_stage(y, 3, nu, rng)
nu5 = generic_move(S, y, 4, rng)
print("(a) coordinated: stage 5 with node c_4 of order 4 available:", nu5 is not None)
assert S.add_stage(y, 4, nu5, rng)
ok = finish(S, rng)
report(S, "(a) coordinated opening")

# same, but stage 3 generic (not coordinated): stage 5 of order 4 with node c_4?
for trial in range(3):
    S = System(k)
    S.add_stage(0, k, [1] + [0] * k, rng)
    x2 = rng.randrange(1, Q); S.add_stage(x2, 1, generic_move(S, x2, 1, rng), rng)
    x3 = rng.randrange(1, Q); S.add_stage(x3, 2, generic_move(S, x3, 2, rng), rng)
    y = rng.randrange(1, Q); S.add_stage(y, 3, generic_move(S, y, 3, rng), rng)
    print("(a') generic stage 3, stage 5 node c_4 order 4 useful available:", generic_move(S, y, 4, rng) is not None)

# (b) all node coincidence patterns for stages 2..5 (orders forced to 1, 2, 3, 4), generic otherwise
found = 0
patterns = 0
for p2 in ['new', 0]:
    for p3 in ['new', 0, 1]:
        for p4 in ['new', 0, 1, 2]:
            for p5 in ['new', 0, 1, 2, 3]:
                patterns += 1
                S = System(k)
                S.add_stage(0, k, [1] + [0] * k, rng)
                good = True
                for (H, p) in [(1, p2), (2, p3), (3, p4), (4, p5)]:
                    yy = rng.randrange(1, Q) if p == 'new' else S.c[p]
                    nu = generic_move(S, yy, H, rng)
                    if nu is None:
                        good = False
                        break
                    S.add_stage(yy, H, nu, rng)
                if good:
                    found += 1
                    print("  pattern", (p2, p3, p4, p5), "reaches stage 5 with order 4")
print(f"(b) generic, {patterns} node patterns: {found} reach a useful order-4 stage 5")

# (c) generic choices, one extra stage whose functional is already available, then stage 5 with node c_4
for trial in range(3):
    S = System(k)
    S.add_stage(0, k, [1] + [0] * k, rng)
    x2 = rng.randrange(1, Q); S.add_stage(x2, 1, generic_move(S, x2, 1, rng), rng)
    x3 = rng.randrange(1, Q); S.add_stage(x3, 2, generic_move(S, x3, 2, rng), rng)
    y = rng.randrange(1, Q); S.add_stage(y, 3, generic_move(S, y, 3, rng), rng)
    z = rng.randrange(1, Q)
    nuz = generic_move(S, z, 4, rng, want_useful=False)   # random legal order-4 functional, any
    # make it useless: take it inside the functionals already available at order 4? (keep generic legal one
    # but require it adds nothing new at order 3)
    Bz = S.legal_nus(z, 4)
    M4 = S.functionals(4)
    # legal functionals that lie in M_4 (useless at every level): intersect span(Bz) with span(M4)
    from engine import nullspace
    nb, nm = len(Bz), len(M4)
    rows = [[Bz[a][i] for a in range(nb)] + [(-M4[b][i]) % Q for b in range(nm)] for i in range(5)]
    ns = nullspace(rows, nb + nm)
    cand = []
    for v in ns:
        f = [sum(v[a] * Bz[a][i] for a in range(nb)) % Q for i in range(5)]
        if any(f):
            cand.append(f)
    # order-3 version instead (if no order-4 useless one): functional in M_3
    H_extra = 4
    if not cand:
        H_extra = 3
        Bz = S.legal_nus(z, 3); M3 = S.functionals(3)
        nb, nm = len(Bz), len(M3)
        rows = [[Bz[a][i] for a in range(nb)] + [(-M3[b][i]) % Q for b in range(nm)] for i in range(4)]
        ns = nullspace(rows, nb + nm)
        cand = [[sum(v[a] * Bz[a][i] for a in range(nb)) % Q for i in range(4)] for v in ns]
        cand = [f for f in cand if any(f)]
    nuz = rand_comb(cand, H_extra + 1, rng)
    assert S.add_stage(z, H_extra, nuz, rng)
    nu5 = generic_move(S, y, 4, rng)
    print(f"(c) trial {trial}: extra stage of order {H_extra} with an available functional; "
          f"stage with node c_4 and order 4 then available: {nu5 is not None}")
    if nu5 is not None:
        S.add_stage(y, 4, nu5, rng)
        finish(S, rng)
        report(S, f"(c) trial {trial}")
