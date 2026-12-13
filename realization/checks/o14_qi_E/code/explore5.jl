# Exploration 5: weighted degree bounds (exact supports) for r = Res_Y(A,R1), u_b = Res_c(W,r), u_c = Res_b(W,r).
# Weights are rational with common denominator d; all arithmetic in integers (scaled by d).
include("parse.jl")
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D, E = P["W"], P["Ds"], P["Es"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
supp(f) = reduce(hcat, [Int.(e) for e in exponent_vectors(f)])'   # nterms x 3
SW, SD, SE, SR1 = supp(W), supp(D), supp(E), supp(R1)
mw(S, w) = maximum(S * w)        # w integer vector (scaled weights)
for (nm, SA) in [("E", SE), ("D", SD)]
    bndr(w) = 18 * mw(SA, w) + 3 * mw(SR1, w) - 54 * w[1]     # scaled by the same factor as w
    best_c = minimum(minimum(bndr([wy, d, 0]) // d for wy in -12d:12d) for d in 1:6)
    best_b = minimum(minimum(bndr([wy, 0, d]) // d for wy in -12d:12d) for d in 1:6)
    println("A = $nm: deg_c r <= $best_c, deg_b r <= $best_b"); flush(stdout)
    nc = Int(floor(best_c)); nb = Int(floor(best_b))
    best = 10^9 // 1; arg = nothing
    for d in 1:4, wc in -6d:6d, wy in -6d:6d
        w = [wy, wc, d]
        bd = (nc * mw(SW, w) + 21 * bndr(w) - 21 * nc * wc) // d
        if bd < best; best = bd; arg = w .// d; end
    end
    println("   deg_b u_b <= $best at weights $arg"); flush(stdout)
    best = 10^9 // 1; arg = nothing
    for d in 1:4, wb in -6d:6d, wy in -6d:6d
        w = [wy, d, wb]
        bd = (nb * mw(SW, w) + 21 * bndr(w) - 21 * nb * wb) // d
        if bd < best; best = bd; arg = w .// d; end
    end
    println("   deg_c u_c <= $best at weights $arg"); flush(stdout)
end
