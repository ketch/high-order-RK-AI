# lin31.jl SEED SECONDS OUT: nine join equations in nine unknowns for 31 stages, random starts
include("o91.jl"); BLAS.set_num_threads(1)
function start31(rng); g() = randn(rng); r(a, b) = a+(b-a)*rand(rng); [r(.1,1.3), r(-.5,2.5), r(-.5,2), r(-.5,2.5), r(0,1.2), r(.1,1.2), 1.5g(), r(-.3,1.5), r(-.3,1.5)]; end
mingap(a) = minimum(abs(a[i]-a[k]) for i in eachindex(a) for k in 1:i-1)
if abspath(PROGRAM_FILE) == @__FILE__
    seed, Tm, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; isfile(out) && error("exists"); rng = MersenneTwister(seed); t0 = time(); n = ok = nz = 0; io = open(out, "w"); st = Float64[]
    while time()-t0 < Tm
        global n, ok, nz; n += 1; v, r = lm(eq31, start31(rng); it=150); push!(st, r); r < 1e-7 || continue; nz += 1
        a, mu, t = allnodes(v); gp = mingap([0; 1; a]); sv = svdvals(ForwardDiff.jacobian(eq31, v)); gp > 1e-5 || continue; ok += 1; println(io, join(v, " ")); flush(io)
        println("res ", round(r, sigdigits=2), " gap ", round(gp, sigdigits=2), " sv ", round(sv[end], sigdigits=2), " v ", round.(v, digits=4), " t ", round.(t, sigdigits=3), " mu ", round.(mu, digits=4)); flush(stdout)
    end
    println("starts ", n, " zeros ", nz, " with gap > 1e-5: ", ok, " quantiles ", round.(sort(st)[1:max(1,n÷10):end], sigdigits=2))
end
