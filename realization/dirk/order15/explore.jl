# Random walk in the 8-dimensional family of linear zeros that prefers points with a short Gauss-Newton step for (E), (H); Newton's method from there.
# usage: explore.jl ZEROFILE SEED SECONDS OUT [TEMPERATURE]
include("solve_nl.jl")
const WG = parse(Float64, get(ENV,"WG","1"))
const W0 = zeros(8)
function gnstep(z, V)
    w = W0; g = w.*g0(z); F = svd((w.*ForwardDiff.jacobian(g0, z))*V); all(isfinite, F.S) || return Inf
    norm(F.V[:,1:6]*((F.U[:,1:6]'*g)./F.S[1:6]))+WG*norm(g)             # the second term keeps the walk away from poles (b_i = 0), where the step is short and |g| about 1
end
function main2()
    zs = [parse.(Float64,split(l)) for l in eachline(ARGS[1])]; rng = MersenneTwister(parse(Int,ARGS[2])); tmax = parse(Float64,ARGS[3]); io = open(ARGS[4],"a"); T = length(ARGS)>4 ? parse(Float64,ARGS[5]) : .25
    W0 .= [(v = sort([scal(length(z)==20 ? [z;.1;.1] : z)[k] for z in zs[1:min(end,200)]]); v[(end+1)÷2]) for k in 1:8]; println("weights ",W0[[1,8]]); nw = length(zs)>20 ? 10 : 150
    t0 = time(); runs = 0; nz = 0; pts = 0; top = Float64[]; chains = 0
    while time()-t0 < tmax
        z = zs[rand(rng,1:length(zs))]; length(z)==20 && (z = [z; .4randn(rng,2)]); ok(z) || continue
        z, _ = walk(rng, z, rand(rng,0:nw), .05); P, V, _ = frame(z); s = gnstep(z, V); h = .05; chains += 1; last = Inf; bestz = z; bests = s; stay = 0
        for k in 1:600
            d = V*randn(rng,8); y = retract(z+h*rand(rng)/norm(d)*d, P)
            if ok(y) && norm(y-z) < 3h
                Py, Vy, _ = frame(y); sy = gnstep(y, Vy); pts += 1; h = min(1.2h,.3)
                if sy < s || rand(rng) < (s/sy)^(1/T); z, P, V, s = y, Py, Vy, sy; end
                if s < bests; bests, bestz, stay = s, z, 0; else; stay += 1; end
            else; h = max(.6h,1e-3); stay += 1; end
            time()-t0 > tmax && break
            if stay > 60
                x, r, nd, it = newton(bestz, zeros(8); w=copy(W0), maxit=80); runs += 1; push!(top, nd)
                if nd < 1e-7; nz += 1; A = C15.all_(x); sp, m = nodesep(A); @printf("ZERO |g| %.1e step %.1e sep %.1e maxc %.2f minb %.0e from step %.2e\n", r, nd, sp, m, minimum(abs,[A.Q.eta;A.Q.b1[C15.WL]]), bests); println(io, Base.join(string.(x)," ")); flush(io); flush(stdout); end
                if 1e-7 <= nd < .05 && r < .02; A = C15.all_(x); sp, m = nodesep(A); @printf("near |g| %.1e step %.1e it %d sep %.1e maxc %.2f minb %.0e from step %.2e\n", r, nd, it, sp, m, minimum(abs,[A.Q.eta;A.Q.b1[C15.WL]]), bests); open(ARGS[4]*".near","a") do f; println(f, Base.join(string.(x)," ")); end; end
                break
            end
        end
        if chains%20==0; @printf("chains %d points %d newton runs %d zeros %d  best final steps %s\n", chains, pts, runs, nz, string(round.(sort(top)[1:min(end,6)],sigdigits=2))); flush(stdout); end
    end
    @printf("END chains %d points %d newton runs %d zeros %d\n", chains, pts, runs, nz)
end
if abspath(PROGRAM_FILE) == @__FILE__; main2(); end
