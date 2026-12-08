# julia tacc.jl WORD K marksfile: where redq.jl loses digits: chain, free levels or top stages in double-double, the rest in double precision
include("redq.jl"); include("dd.jl"); wd = ARGS[1]; K = parse(Int, ARGS[2]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[3]) if startswith(l, "$K ")][1]
P = RK(Float64, 5, wd, K, MK); Q = RK(DD, 5, wd, K, DD.(MK)); rng = MersenneTwister(3); ic, il, it = parts(P); rd(x::AbstractArray) = rd.(x); rd(x::DD) = Float64(x); up(x::AbstractArray) = up.(x); up(x::Float64) = DD(x); cv(h, Z) = map(h, Z)
for _ in 1:10
    v = start(P, rng); w = DD.(v); safe(z -> eqs(P, z), v) === nothing && continue; C, Z = chain(P, v[ic]), lower(P, v[il]); Cd, Zd = chain(Q, w[ic]), lower(Q, w[il]); e = Float64.(topst(Q, Cd, Zd, w[it])); t(C, Z) = norm(topst(P, C, Z, v[it]) .- e); CR, ZR = cv(rd, Cd), cv(rd, Zd); td(C, Z) = norm(Float64.(topst(Q, C, Z, w[it])) .- e)
    @printf("|r| %.1e errors: all in double %.0e; chain dd %.0e; levels dd %.0e; both dd %.0e; only chain in double %.0e; only levels in double %.0e; rounded chain %.0e; rounded levels %.0e; basis Q %.0e\n", norm(e), t(C, Z), t(CR, Z), t(C, ZR), t(CR, ZR), td(cv(up, C), Zd), td(Cd, cv(up, Z)), td(cv(up, CR), Zd), td(Cd, cv(up, ZR)), norm(C.Q-CR.Q))
end
