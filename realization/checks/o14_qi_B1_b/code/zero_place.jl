# Zero normalized node on the ordinary II-beta chart: place tests on the admissible primes found by Singular
# (code/sing_zeroD.sing, code/sing_zeroT.sing; lex Groebner bases in work/<case>_prime<i>_lex.txt, variables D > X > k).
# For a prime with lex basis {g(k), X - r1(k) [, D - r2(k)]}: at a simple root k0 of g modulo p (denominators units),
# recover X0 (and D0), solve the zero-node rows 2..6 for the remaining linear unknowns (rank 3 resp. 2 with a unit
# homogenizing coordinate), form the scale polynomial from row 1 (degree 6, unit leading and constant coefficients),
# and test the reflected plane at EVERY root of it over F_p-bar. A root is excluded in characteristic zero if rank 4,
# det H a unit, and (membership fails or tau != 0).
# usage: julia zero_place.jl zeroD|zeroT file p1 p2 ...
include(joinpath(@__DIR__, "setup.jl"))
include(joinpath(@__DIR__, "opp.jl"))
S = build_source()
case = ARGS[1]; fname = ARGS[2]
txt = replace(read(fname, String), "\n" => "")
gens_str = split(txt, ",")
const QL, (Dl, Xl, kl) = polynomial_ring(QQ, ["D", "X", "k"])
function sing2julia(g)   # Singular short output -> Julia expression
    g = replace(g, r"([DXk])(\d+)" => s"\1^\2")
    g = replace(g, r"(\d)([DXk])" => s"\1*\2")
    for _ in 1:2
        g = replace(g, r"([DXk])([DXk])" => s"\1*\2")
    end
    g = replace(g, "/" => "//")
    replace(g, "D" => "Dl", "X" => "Xl", "k" => "kl")
end
lexg = [eval(Meta.parse(sing2julia(g))) for g in gens_str]
println(case, ": ", length(lexg), " lex generators; leading monomials ", [leading_monomial(g) for g in lexg])
gk = [g for g in lexg if degree(g, 1) == 0 && degree(g, 2) == 0][1]
gX = [g for g in lexg if degree(g, 1) == 0 && degree(g, 2) == 1]
gD = [g for g in lexg if degree(g, 1) == 1]
println("base degree ", degree(gk, 3))
function ev_k(g, F, k0)   # evaluate a polynomial in kl only
    sum(fq(F, cf) * k0^ex[3] for (cf, ex) in zip(coefficients(g), exponent_vectors(g)); init = zero(F))
end
function solve_lin_coord(g, var, F, k0, X0)   # g = a * var + b with a, b evaluated at k0 (and X0 when var = D)
    a = zero(F); b = zero(F)
    for (cf, ex) in zip(coefficients(g), exponent_vectors(g))
        base = fq(F, cf) * k0^ex[3] * (var == 1 ? X0^ex[2] : one(F))
        var == 2 && ex[1] != 0 && error("unexpected D in the X relation")
        if ex[var] == 1
            a += base
        elseif ex[var] == 0
            b += base
        else
            error("not linear")
        end
    end
    iszero(a) && error("non-unit leading coefficient")
    -b // a
end
nval(F, k0, X0) = [sum(fq(F, cf) * k0^ex[1] * X0^ex[2] for (cf, ex) in zip(coefficients(S.n[j]), exponent_vectors(S.n[j]))) for j in 1:6]
function place(p)
    F = GF(p); Fx, xv = polynomial_ring(F, "x")
    gp = Fx([zero(F); [zero(F) for _ in 1:degree(gk, 3)]])
    gp = sum(fq(F, cf) * xv^ex[3] for (cf, ex) in zip(coefficients(gk), exponent_vectors(gk)))
    degree(gp) == degree(gk, 3) || return 0
    nplaces = 0
    for (fct, e) in factor(gp)
        (degree(fct) == 1 && e == 1) || continue
        k0 = -coeff(fct, 0) // coeff(fct, 1)
        X0 = try solve_lin_coord(gX[1], 2, F, k0, zero(F)) catch; continue end
        D0 = case == "zeroT" ? (try solve_lin_coord(gD[1], 1, F, k0, X0) catch; continue end) : zero(F)
        n = nval(F, k0, X0)
        if case == "zeroD"
            A = matrix(F, 5, 4, [c for j in 2:6 for c in (-j * (j + 1) * n[j-1], -(j + 1) * n[j], -n[j], (j + 1) * (j + 2) * n[j])])
        else
            A = matrix(F, 5, 3, [c for j in 2:6 for c in (j * D0 * n[j-1] - (j + 1) * n[j], -n[j], -j * (j + 1) * D0 * n[j-1] + (j + 1) * (j + 2) * n[j])])
        end
        rk = rank(A); Kb = kernel(A; side = :right)
        msg = "p=$p k0=$k0 X0=$X0 D0=$D0 rank=$rk"
        if size(Kb, 2) != 1 || iszero(Kb[end, 1])
            println(msg, "  [kernel not a unique affine point: inconclusive]"); continue
        end
        sol = [Kb[i, 1] // Kb[end, 1] for i in 1:size(Kb, 1)]
        Fc, cv = polynomial_ring(F, "c")
        th = sum(fq(F, W0[j]) * cv^j * n[j] for j in 1:6)
        f1 = sum(fq(F, WF1[j]) * cv^j * n[j] for j in 1:6)
        if case == "zeroD"
            T0, s0, be0 = sol[1], sol[2], sol[3]
            iszero(T0) && (println(msg, " T0 = 0 [inconclusive]"); continue)
            theta = -(2 * (s0 - 3) + be0) * n[1] // (2 * T0)
            Pc = th - theta
        else
            T0 = zero(F); s0, be0 = sol[1], sol[2]
            Pc = D0 * (s0 - 2) * th + D0 * fq(F, KAPPA) * f1 - (2 * (s0 - 3) + be0) * n[1]
        end
        guards = [k0, k0 - 1, X0, ev_k(gk, F, k0) * 0 + (6 * k0 * X0^2 - 15 * k0 * X0 + 10 * k0 - 4 * X0^3 + 9 * X0^2 - 5 * X0), D0 - T0, D0 - X0, T0 - X0]
        msg *= " T0=$T0 s=$s0 beta=$be0 guards nonzero=$(all(!iszero, guards)) deg Pc=$(degree(Pc)) const nonzero=$(!iszero(coeff(Pc, 0)))"
        allex = true
        for (h, eh) in factor(Pc)
            d = degree(h)
            FF, gg = finite_field(p, d, "g")
            Fy, yv = polynomial_ring(FF, "y")
            emb(z) = FF(lift(ZZ, z))
            hy = sum(emb(coeff(h, i)) * yv^i for i in 0:d)
            rts = roots(hy)
            for c0 in rts
                nn = [emb(z) for z in n]
                r = source_and_opposite(c0, nn, emb(D0), emb(T0), emb(s0), emb(be0))
                ex = r.rank == 4 && !iszero(r.detH) && (!r.memb || !iszero(r.tau))
                allex &= ex
                msg *= "\n    root of a degree-$d factor (mult $eh): Eid=0:$(all(iszero, r.Eid)) rank=$(r.rank) detH!=0:$(!iszero(r.detH)) memb=$(r.memb) tau!=0:$(!iszero(r.tau)) excluded=$ex"
            end
        end
        println(msg, "\n  => all scale roots excluded at this place: ", allex)
        nplaces += 1
        nplaces >= 2 && break
    end
    nplaces
end
for p in parse.(Int, ARGS[3:end])
    place(p)
end
