# rel31.jl SEED SECONDS OUT: relaxed problem for 31 stages (nodes and t free: 11 unknowns, 9 equations), random starts
include("cx31.jl"); include("lm.jl"); BLAS.set_num_threads(1)
const ERR2 = Union{Sing, SingularException, DomainError, LAPACKException}
safe(f, v) = try q = f(v); all(isfinite, q) ? q : nothing catch e; e isa ERR2 ? nothing : rethrow() end
startR(rng) = (g() = randn(rng); r(a, b) = a+(b-a)*rand(rng); [r(0,1.2), r(0,1.2), r(0,1.2), r(0,1.2), g(), g(), g(), r(.1,1.2), 1.5g(), r(-.3,1.5), r(-.3,1.5)])
function nod31(v)
    j, m, or = mats(v[1:4], [1; v[5:7]], v[8:11]); C = [[1.,0,0,0]]; R = [or]; for i in 2:4; push!(C, j*C[end]); push!(R, j'*R[end]); end; C = C[4:-1:1]; mu = [dot(R[i], m*C[i])/dot(R[i], C[i]) for i in 1:4]; [v[1:4]; mu; 1 .- v[8]*[1; v[10:11]]]
end
mingap(a) = minimum(abs(a[i]-a[k]) for i in eachindex(a) for k in 1:i-1)
if abspath(PROGRAM_FILE) == @__FILE__
    seed, Tm, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; isfile(out) && error("exists"); rng = MersenneTwister(seed); t0 = time(); n = nz = ok = 0; io = open(out, "w"); st = Float64[]
    while time()-t0 < Tm
        global n, nz, ok; n += 1; v, r = lm(Fr, startR(rng); it=150); push!(st, r); r < 1e-8 || continue; nz += 1; a = nod31(v); gp = mingap([0; 1; a]); gp > 1e-4 || continue; ok += 1; println(io, join(v, " ")); flush(io)
        ok < 20 && (println("res ", round(r, sigdigits=2), " gap ", round(gp, sigdigits=2), " sv ", round(svdvals(ForwardDiff.jacobian(Fr, v))[end], sigdigits=2), " ", round.(v, digits=3), " mu ", round.(a[5:8], digits=3)); flush(stdout))
    end
    println("starts ", n, " zeros ", nz, " gap > 1e-4: ", ok, " quantiles ", round.(sort(st)[1:max(1,n÷10):end], sigdigits=2))
end
