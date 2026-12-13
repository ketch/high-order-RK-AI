# Verify mod-p cofactor certificates (files written by Singular's lift; never trusted):
#   Y-chart:  G_j = sum_i F_i T[i,j] for F = (W, D, E, R1), then count the monomials outside <LM(G)>:
#             dim F_p[Y,c,b]/<F mod p> <= that count.
#   z-chart:  Gz_j = sum_i Fz_i Tz[i,j] for Fz = (W, Dz, Ez, R1z, z^10), count outside <LM(Gz)>;
#             z^10 = sum_i Fz11_i Tst[i] for Fz11 = (W, Dz, Ez, R1z, z^11).
# F and Fz are rebuilt here from the input files with the own parser (not read from Singular).
include("parse.jl")
p = parse(Int, ARGS[1]); dir = ARGS[2]
Fp = Native.GF(p)
function readlist(Rp, path, vars)
    s = read(path, String)
    parts = filter(!isempty, split(replace(s, r"\s" => ""), ','))
    [to_poly_mod(Rp, q, vars) for q in parts]
end
function to_poly_mod(Rp, s, vars)
    C = MPolyBuildCtx(Rp)
    for (cf, e) in parse_terms(s, vars)
        push_term!(C, Fp(mod(cf, p)), e)
    end
    finish(C)
end
function count_std(G)
    lms = [exponent_vector(leading_monomial(g), 1) for g in G if !iszero(g)]
    n = [minimum((e[i] for e in lms if all(e[j] == 0 for j in 1:3 if j != i)); init=typemax(Int)) for i in 1:3]
    any(==(typemax(Int)), n) && return -1
    cnt = 0
    for i in 0:n[1]-1, j in 0:n[2]-1, k in 0:n[3]-1
        any(e -> e[1] <= i && e[2] <= j && e[3] <= k, lms) || (cnt += 1)
    end
    cnt
end
function check(F, G, T)
    nF, nG = length(F), length(G)
    @assert length(T) == nF * nG "cofactor count $(length(T)) != $(nF)*$(nG)"
    # Singular writes matrices row by row: T[i,j] at position (i-1)*nG + j
    ok = all(G[j] == sum(F[i] * T[(i-1)*nG + j] for i in 1:nF) for j in 1:nG)
    ok
end
const V = ["Y", "c", "b"]
RZ, _ = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(RZ, "../in/b1_polys.txt", V)
W, D, E = P["W"], P["Ds"], P["Es"]
R1 = to_poly(RZ, read("../in/R1_Q.txt", String), V)
if isfile("$dir/lift_Y_$(p)_G.txt")
    Rp, (Y, c, b) = polynomial_ring(Fp, V; internal_ordering=:degrevlex)
    red(f) = map_coefficients(x -> Fp(x), f; parent=Rp)
    F = [red(W), red(D), red(E), red(R1)]
    G = readlist(Rp, "$dir/lift_Y_$(p)_G.txt", V)
    T = readlist(Rp, "$dir/lift_Y_$(p)_T.txt", V)
    t = @elapsed ok = check(F, G, T)
    println("Y-chart: ", length(G), " elements; F*T == G: ", ok, " (", round(t, digits=1), " s); cofactor terms ", sum(length, T),
            "; monomials outside <LM(G)>: ", count_std(G))
    flush(stdout)
end
if isfile("$dir/lift_Z_$(p)_G.txt")
    Rz, (z, cz, bz) = polynomial_ring(Fp, ["z", "c", "b"]; internal_ordering=:degrevlex)
    function zchart(f)
        d = degree(f, 1); C = MPolyBuildCtx(Rz)
        for (co, ex) in zip(coefficients(f), exponent_vectors(f)); push_term!(C, Fp(co), [d - ex[1], ex[2], ex[3]]); end
        finish(C)
    end
    @assert degree(D, 1) == 3 && degree(E, 1) == 3 && degree(R1, 1) == 18 && degree(W, 1) <= 0
    Fz = [zchart(W), zchart(D), zchart(E), zchart(R1), z^10]
    Gz = readlist(Rz, "$dir/lift_Z_$(p)_G.txt", ["z", "c", "b"])
    Tz = readlist(Rz, "$dir/lift_Z_$(p)_T.txt", ["z", "c", "b"])
    println("z-chart N=10: ", length(Gz), " elements; Fz*Tz == Gz: ", check(Fz, Gz, Tz), "; monomials outside <LM(Gz)>: ", count_std(Gz))
    Fz11 = [zchart(W), zchart(D), zchart(E), zchart(R1), z^11]
    Tst = readlist(Rz, "$dir/lift_Z_$(p)_stab.txt", ["z", "c", "b"])
    println("z^10 in <W, Dz, Ez, R1z, z^11>: ", check(Fz11, [z^10], Tst))
end
