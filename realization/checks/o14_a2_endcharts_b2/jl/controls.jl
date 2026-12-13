# Controls for checker B2.
# (1) Planted central solutions modulo 31 (construction of the previous checker's control_central.jl: README Section 6
#     parametrization of the node identity with the division imposed, c = 1): my node eliminant S (sval.jl, contents 1)
#     must vanish at every planted shape (positive control) and the fiber check must list the planted (c,w).
# (2) The residue points quoted in cgpt/order14-24/interior/end_checks/README.md ("Compact curves") as deletion
#     controls, (p,k,u,c,w), read as data in my compact coordinates: C(k,u) = 0, S(k,u) = 0, the residue (c,w)
#     solves Phi = 0 and the 21 node minors, and the division value D'(c,w) is nonzero.
include("sval.jl")
function planted(p, nwant)
    K = GF(p); KCv = [K(x) for x in KC]
    found = 0
    function shapeF(w, B, D, E)
        A = -inv(w); F = [zero(K) for _ in 0:7]; F[2] = one(K)
        for j in 2:7
            F[j+1] = KCv[j] - (A - B * w - D * w * inv(K(j))) * F[j] - (B + D * inv(K(j - 1)) + E * inv(K(j * (j - 1)))) * F[j-1]
        end
        F
    end
    for wi in 2:p-1, Bi in 0:p-1, Di in 0:p-1, Ei in 0:p-1
        w = K(wi); F = shapeF(w, K(Bi), K(Di), K(Ei))
        (iszero(F[7]) && iszero(F[8])) || continue
        f = F[2:6]; iszero(f[5]) && continue
        M = signedM(Qmat(f)); all(iszero, M) && continue
        Kw, _ = polynomial_ring(K, "w"; cached=true)
        iszero(evaluate(Dprime_w(M, one(K), false, Kw), w)) || continue
        s = Sval(f, one(K), one(K))
        res = fiber_check(f)
        cl = res[1] == :candidates ? res[2] : (res[1] == :degenerate ? res[3] : [])
        hit = any(x -> x[1] == "1" && x[2] == "affine w" && iszero(evaluate(x[3], w)), cl)
        found += 1
        println("planted shape $(f), w = $w: S(f) = $s (must be 0); fiber check lists the planted (1, w): $hit")
        found >= nwant && return
    end
end
function quoted(i, p, k0, u0, c0, w0)
    name, f, C = load_spec("specs/chart$i.json")
    K = GF(p); k0 = K(k0); u0 = K(u0); c0 = K(c0); w0 = K(w0)
    Cv = evalQP(C, k0, u0)
    fv = [evalQP(x, k0, u0) for x in f]
    s = Sval(fv, contM(i, k0), k0^2)
    M = signedM(Qmat(fv))
    Kc, _ = polynomial_ring(K, "c"; cached=true)
    phi = evaluate(Phipoly(M, Kc), c0)
    mins, Kw = node_minors_w(fv, c0, false)
    nm = all(iszero(evaluate(m, w0)) for m in mins)
    dv = evaluate(Dprime_w(M, c0, false, Kw), w0)
    println("chart $i quoted (p,k,u,c,w) = ($p,$k0,$u0,$c0,$w0): C = $Cv, S = $s, Phi(c) = $phi, node minors vanish: $nm, division value D'(c,w) = $dv; fiber check: ", fiber_check(fv)[1])
end
planted(31, 6)
quoted(1, 1013, 448, 897, 955, 782)
quoted(2, 1009, 58, 387, 55, 49)
quoted(3, 1009, 170, 542, 109, 53)
