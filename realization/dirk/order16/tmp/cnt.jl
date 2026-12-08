# rank of the join equations: zeros of the linear system with general halves (24 unknowns) by LM; usage cnt.jl SEED SECONDS MODE(gen|t7) OUT
include("../lin16.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); m7 = ARGS[3]=="t7"; nl = m7 ? 11 : 12
hl(p) = m7 ? t7half(p) : genhalf(p)
ftot(q) = (L = hl(q[1:nl]); R = genhalf(q[nl+1:end]); [L.E; R.E; joinres(L.U,R.U)[1]])
u() = -.1+1.2rand(rng); n(s) = s*randn(rng)
sg1() = [rand(rng); n(2); n(.3); u(); u(); n(.3); u(); u(); n(.3); u(); u(); u()]
sl() = m7 ? [rand(rng); n(1); n(.3); u(); u(); n(.3); u(); u(); u(); u(); u()] : sg1()
sep(x) = minimum(abs(x[i]-x[j]) for i in 1:length(x) for j in 1:i-1)
function half(f, s, tol)
    for _ in 1:400
        q = s(); r = try lm(f, q; maxit=60); catch; continue; end
        r[2] < 1e-10 && maximum(abs,r[1]) < 4 && (H = r[1]; return H)
    end
    nothing
end
function main()
    t0 = time(); k = 0; ok = 0; best = Float64[]; io = open(ARGS[4],"a"); Lp = []; Rp = []
    fL(q) = hl(q).E; fR(q) = genhalf(q).E
    good(h) = sep([0; h.x[5:12]]) > 5e-3
    while time()-t0 < tmax
        if length(Lp) < 60 || rand(rng) < .1
            q = half(fL, sl, 1e-10); q !== nothing && good(hl(q)) && push!(Lp, q)
            q = half(fR, sg1, 1e-10); q !== nothing && good(genhalf(q)) && push!(Rp, q)
            (isempty(Lp) || isempty(Rp)) && continue
        end
        k += 1; q = [rand(rng,Lp); rand(rng,Rp)]; r = try lm(ftot, q; maxit=150, stepmax=.3); catch; continue; end
        q, res, it = r; push!(best, res)
        if res < 1e-9
            L = hl(q[1:nl]); R = genhalf(q[nl+1:end]); j = joinres(L.U,R.U); nd = [0; L.x[5:12]; j[3]; 1 .- R.x[5:12]; 1]
            sv = svdvals(ForwardDiff.jacobian(ftot,q)); ok += 1
            @printf("ZERO res %.0e it %d sep %.1e maxq %.1f k13 %.3f x13 %.3f g %.0e gap: ", res, it, sep(nd), maximum(abs,q), j[2], j[3], j[4]); println(round.(sv[end-12:end],sigdigits=2)); flush(stdout)
            println(io, join(q," ")); flush(io)
        end
    end
    println("pool ",length(Lp)," ",length(Rp)," tries ",k," zeros ",ok," best ", sort(best)[1:min(end,6)])
end
main()
