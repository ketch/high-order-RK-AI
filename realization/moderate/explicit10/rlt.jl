# julia rlt.jl K marks seed seconds [INIT]: success rate of the lifted equations (lt.jl)
include("lt.jl")
const NLE = get(ENV, "NLE", "0") == "1"; const LMIN = parse(Float64, get(ENV, "LMIN", "1e-4")); const SMAX = parse(Float64, get(ENV, "SMAX", ".5")); const NIT = parse(Int, get(ENV, "NIT", "300")); WHY = Dict{Symbol,Int}(); kk = 0
function main()
    global kk
    K = parse(Int, ARGS[1]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[2]) if startswith(l, "$K ")]; rng = MersenneTwister(parse(Int, ARGS[3])); lim = parse(Float64, ARGS[4]); BLAS.set_num_threads(1); P = LT(Float64, 5, K, MK[1]); f(z) = eqs(P, z); v = start(P, rng); println("relation ", relF(P.F, P.q.p.c.TM[1:12, 1:12], P.q.p.c.JM[1:12, 1:12])[2], " unknowns ", length(v), " equations ", length(f(v)))
    J = ForwardDiff.jacobian(f, v); println("sv ", round.(svdvals(J), sigdigits=2)); f(v); tt = @elapsed for _ in 1:20; ForwardDiff.jacobian(f, v); end; println("Jacobian ", tt/20*1e3, " ms")
    best = Float64[]; t = 0; nz = 0; t0 = time(); tp = t0
    while time()-t0 < lim
        t += 1; if NLE; v, st, k, why = nle(f, f, start(P, rng); it=NIT, tol=1e-9, lmin=LMIN, smax=SMAX, vmax=60.0); WHY[why] = get(WHY, why, 0)+1; kk += k; r = safe(f, v); r = r === nothing ? Inf : norm(r); else; v, r = lmg(f, start(P, rng); it=300, pat=parse(Int, get(ENV, "PAT", "12")), geo=false); end; isfinite(r) && push!(best, r)
        if r < 1e-7 && NLE; v, r = lmg(f, v; it=20, geo=false, tol=1e-13); end; if r < 1e-9; nz += 1; D = eqs(P, v; detail=true); sv = svdvals(ForwardDiff.jacobian(f, v)); @printf("zero t %d r %.0e sv %.0e %.0e chain %s y %s sizes %s %.0f s\n", t, r, sv[1], sv[47], round.(v[1:1+P.q.p.I], digits=3), round.([D.y, D.y3, D.y2, D.rho], digits=3), join([@sprintf("%.0e", z) for z in D.sizes], " "), time()-t0); flush(stdout); end
        if time()-tp > 20; tp = time(); b = sort(best); @printf("%d starts, zeros %d, quantiles %.0e %.0e %.0e %.0e, %.0f s", t, nz, b[1], b[max(1, end÷100)], b[max(1, end÷10)], b[max(1, end÷2)], time()-t0); println(" ", WHY, " steps ", kk); flush(stdout); end
    end
end
main()
