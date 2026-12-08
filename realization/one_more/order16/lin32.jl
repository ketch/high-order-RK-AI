# lin32.jl SEED SECONDS OUT: solutions of the six join equations (15 unknowns) from random starts
include("o16.jl"); include("lm.jl"); BLAS.set_num_threads(1)
function startv(rng)
    g() = randn(rng); r(a, b) = a+(b-a)*rand(rng); [r(.05,1.3), r(0,1.2), 2g(), r(0,1.2), r(0,1.2), g(), r(0,1.2), g(), g(), r(.1,1.2), 1.5g(), r(-.3,1.5), r(-.3,1.5), r(-.3,1.5), g()]
end
function gaps(v, cs)
    (nd, P, Q), G = joinmats(v, cs); e = [q == G.k for q in 1:3]; f = [q == G.i for q in 1:3]; j = G.j; V = [j*j*e, j*e, e]; U = [f, j'*f, (j*j)'*f]; mu = [dot(U[q], G.m*V[q])/dot(U[q], V[q]) for q in 1:3]
    a = [0; 1; nd; mu; 1 .- v[10]*[1; v[12:14]]]; minimum(abs(a[i]-a[k]) for i in eachindex(a) for k in 1:i-1), mu
end
if abspath(PROGRAM_FILE) == @__FILE__
    seed, T, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; isfile(out) && error("exists"); rng = MersenneTwister(seed); t0 = time(); n = ok = 0; io = open(out, "w")
    while time()-t0 < T
        global n, ok; n += 1; cs = rand(rng, 1:2); f = v->lineq(v, cs); v, r = lm(f, startv(rng)); r < 1e-8 || continue
        gp, mu = gaps(v, cs); gp > 1e-4 || continue; ok += 1; println(io, cs, " ", join(v, " ")); flush(io); ok < 25 && println(cs, " res ", round(r, sigdigits=2), " gap ", round(gp, sigdigits=2), " sv ", round(svdvals(ForwardDiff.jacobian(f, v))[end], sigdigits=2), " v ", round.(v, digits=3), " mu ", round.(mu, digits=3))
    end
    println("starts ", n, " zeros with gap > 1e-4: ", ok)
end
