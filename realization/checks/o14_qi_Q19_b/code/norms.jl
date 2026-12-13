# Exact norms R_i(k) = Res_x(C, v_i) (formal x-degrees 29, 8) over Q, by exact evaluation at integer k
# and interpolation; their orders at every opening base and at k = oo (binary degree 29*14 + 8*48 = 790).
# Control for the place enumeration: sum over places above a base of ord_P(v_i) = deg(L) * ord_L(R_i).
include(joinpath(@__DIR__, "load.jl"))
C, v = load_regular(ARGS[1])
Qk, k = polynomial_ring(QQ, "k"); Qx, X = polynomial_ring(QQ, "X")
spec(P, k0) = sum(coeff(P, [i, j]) * QQ(k0)^i * X^j for i in 0:degree(P,1) for j in 0:degree(P,2))
bound = 790
xs = Dict(i => QQFieldElem[] for i in 1:5); ys = Dict(i => QQFieldElem[] for i in 1:5)
k0 = -400
while length(xs[1]) < bound + 3
    global k0 += 1
    c = spec(C, k0); degree(c) == 29 || continue
    vs = [spec(y, k0) for y in v]
    all(degree(y) == 8 for y in vs) || continue
    for i in 1:5; push!(xs[i], QQ(k0)); push!(ys[i], resultant(c, vs[i])); end
end
bases = [k, k-1, 2k-1, 2k-3, 6k-5, 3k-5, k-2, 3k^2-3k-1, 6k^2-15k+10, 6k^2-9k+1, 9k^2-23k+15, 18k^3-39k^2+25k-3,
         108k^8-1053k^6+567k^5+4761k^4-9180k^3+6243k^2-1515k+125,
         60912k^8-532224k^7+2011644k^6-4273104k^5+5541752k^4-4453415k^3+2140265k^2-554250k+58500,
         81648k^10-800064k^9+3484864k^8-8828140k^7+14281361k^6-15227473k^5+10633872k^4-4651690k^3+1150308k^2-129875k+5225,
         22009688064k^16-350637196032k^15+2597992683264k^14-11862821107872k^13+37287418208976k^12-85350181443168k^11+146774121101288k^10-192826846784450k^9+194875631481045k^8-151357850834484k^7+89601082110818k^6-39779813041828k^5+12907168340415k^4-2942256483616k^3+442714516860k^2-39289817520k+1558656000]
function vord(R, L); o = 0; while iszero(rem(R, L)); R = divexact(R, L); o += 1; end; o; end
for i in 1:5
    R = interpolate(Qk, xs[i][1:bound+1], ys[i][1:bound+1])
    @assert all(evaluate(R, xs[i][j]) == ys[i][j] for j in bound+2:length(xs[i]))
    println("R_", i, ": degree ", degree(R), ", order at oo ", bound - degree(R))
    for (n, L) in enumerate(bases); println("ORD R_", i, " base ", n - 1, " ", vord(R, L)); end
    println("ORD R_", i, " base inf ", bound - degree(R))
    rest = R
    for L in bases; while iszero(rem(rest, L)); rest = divexact(rest, L); end; end
    println("     degree left after removing all bases: ", degree(rest))
end
