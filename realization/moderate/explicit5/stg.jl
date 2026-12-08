# julia stg.jl q K ords nT profile v np nstarts seed: staged solution of the quadratic conditions (fp6.jl), residual after each row
include("fp6.jl")
q, K = parse.(Int, ARGS[1:2]); ords = parse.(Int, split(ARGS[3], ",")); nT = parse(Int, ARGS[4]); vv, np, ns, sd = parse.(Int, ARGS[6:9]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
function main()
    p = FP(Float64, q, K, ords, nT, ARGS[5], vv, np); lin(v) = eqs(p, v; quad=false); F(v) = eqs(p, v)
    for t in 1:ns
        t0 = time(); v, r = lm(lin, start(p, rng); it=150); r < 1e-9 || continue; nl = length(lin(v)); v = extend(p, v); k = 0; R = Float64[]
        for H in [p.ords; fill(p.K, p.nT)]; k += perrow(p, H); perrow(p, H) == 0 && continue; v, r = lmw(z -> F(z)[1:nl+k], v; rounds=10, it=60, pat=15, la=1e-3, tol=1e-9, stop=.9); push!(R, r); r < 1e-6 || break; end
        O = rows(p, eqs(p, v[1:nun(p)]; detail=true, quad=false).info)[1]
        @printf("%d stages %s  %.1f s y %s z %s x %s\n", t, join([@sprintf("%.0e", a) for a in R], " "), time()-t0, join([@sprintf("%.4f", o[2]) for o in O], " "), join([@sprintf("%.0e", o[3]/norm(o[5])) for o in O], " "), round.(v[p.nf+1:p.nf+nT], digits=3)); flush(stdout)
    end
end
main()
