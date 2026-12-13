# Positive and negative controls for the A2 central conditions with the opening tests dropped, modulo a small prime.
# Planted one-end solutions are built from the README Section 6 parametrization of the node identity
#   K = (A + B x)(x - w) F + D (x - w) J F + E J^2 F,  A = -1/w, F_1 = 1  (physical units, c = 1):
#   for j = 2..7:  F_j + (A - B w - D w / j) F_{j-1} + (B + D/(j-1) + E/(j(j-1))) F_{j-2} = K_j,  F_0 = F_6 = F_7 = 0.
# Search (w, B, D, E) over F_p with both constraints (j = 6, 7) and the division u~(1-w) = 0; at each planted shape the
# fiber check of engine.jl (which knows nothing of the parametrization) must list (c, w) = (1, w) as a candidate
# (positive control). Moving w by one must remove it (negative control).
include("engine.jl")
p = parse(Int, ARGS[1]); nwant = parse(Int, ARGS[2])
K = GF(p)
KCv = [K(x) for x in KC]
found = 0; tried = 0
function shapeF(w, B, D, E)
    A = -inv(w)
    F = [zero(K) for _ in 0:7]   # F[j+1] = F_j
    F[2] = one(K)
    for j in 2:7
        rhs = KCv[j] - (A - B * w - D * w * inv(K(j))) * F[j] - (B + D * inv(K(j - 1)) + E * inv(K(j * (j - 1)))) * F[j-1]
        F[j+1] = rhs
    end
    F
end
for wi in 2:p-1
    global found, tried
    w = K(wi)
    for Bi in 0:p-1, Di in 0:p-1
        B = K(Bi); D = K(Di)
        # j = 7 constraint is affine in E once F_5, F_6 are known; F depends on E, so scan E
        for Ei in 0:p-1
            E = K(Ei)
            F = shapeF(w, B, D, E)
            (iszero(F[7]) && iszero(F[8])) || continue       # F_6 = F_7 = 0
            f = F[2:6]
            (iszero(f[5])) && continue
            tried += 1
            Q = Qmat(f); M = signedM(Q)
            all(iszero, M) && continue
            Kw, ww = polynomial_ring(K, "w"; cached=true)
            Dw = Dprime_w(M, one(K), false, Kw)
            iszero(evaluate(Dw, w)) || continue
            res = fiber_check(f)
            cl = res[1] == :candidates ? res[2] : (res[1] == :degenerate ? res[3] : [])
            hit = any(x -> x[1] == "1" && x[2] == "affine w" && iszero(evaluate(x[3], w)), cl)
            # negative control: the same shape must not admit the node w+1 at c = 1
            mins, Kw2 = node_minors_w(f, one(K), false)
            neg = all(iszero(evaluate(m, w + 1)) for m in mins) && iszero(evaluate(Dprime_w(M, one(K), false, Kw2), w + 1))
            found += 1
            println("planted shape ", [string(x) for x in f], " w=", w, " B=", B, " D=", D, " E=", E,
                    ": fiber check ", res[1], ", planted (c,w)=(1,$w) among candidates: ", hit, "; (1,w+1) passes: ", neg)
            flush(stdout)
            found >= nwant && (println("node solutions tried: $tried"); exit(0))
        end
    end
end
