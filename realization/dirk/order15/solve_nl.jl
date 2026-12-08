# Tree equations (E) (7 numbers, rank 5) and (H) on the 8-dimensional set of zeros of the linear system.
# usage: solve_nl.jl ZEROFILE SEED SECONDS OUT [planted]      planted: the right side is the value at another point of the same family
include("core.jl"); using .C15, LinearAlgebra, Random, ForwardDiff, Printf
const SEP = 5e-4; const MAXC = 3.0; const NW = parse(Int, get(ENV,"NW","60"))
nodesep(A) = (v = [0.; A.L.x[5:11]; A.xm; 1 .- A.R.x[1:11]]; (minimum(abs(v[i]-v[j]) for i in 1:length(v) for j in 1:i-1), maximum(abs,v)))
function retract(z, P)                                                    # P: pseudoinverse of the linear Jacobian
    for it in 1:15
        r = C15.linres(z); n = norm(r); n < 3e-12 && return z; (isfinite(n) && n < .5) || return nothing; z = z-P*r
    end
    norm(C15.linres(z)) < 1e-10 ? z : nothing
end
function frame(z)
    F = svd(ForwardDiff.jacobian(C15.linres, z), full=true); F.V[:,1:14]*Diagonal(1 ./F.S[1:14])*F.U[:,1:14]', F.V[:,15:22], F.S
end
g0(z) = (Q = C15.all_(z).Q; [Q.E; Q.H])
scal(z) = (Q = C15.all_(z).Q; [fill(1/Q.scE,7); 1/Q.sH])
function ok(z); z === nothing && return false; A = C15.all_(z); s, m = nodesep(A); s > SEP && m < MAXC; end
"random walk in the family, adaptive step; returns the point and the distance from the start"
function walk(rng, z, n, h)
    z0 = z; P, V, _ = frame(z); dir = randn(rng,22)
    for _ in 1:n
        dir = .7dir+.7randn(rng,22); d = V*(V'*dir); y = retract(z+h/norm(d)*d, P)
        if ok(y) && norm(y-z) < 3h; z = y; P, V, _ = frame(z); h = min(1.5h,.2); else; h = max(h/2,1e-4); dir = -dir; end
    end
    z, norm(z-z0)
end
function barrier(z::AbstractVector{S}) where S                            # grows if two nodes merge or a weight tends to 0
    A = C15.all_(z); v = [zero(S); A.L.x[5:11]; A.xm; 1 .- A.R.x[1:11]]; f = zero(S)
    for i in 1:length(v), j in 1:i-1; e = (v[i]-v[j])^2; f += log(1+1e-4/e); end
    for b in [A.Q.b1[C15.WL]; A.Q.eta]; f += .1log(1+1e-8/b^2); end
    for x in v; x > 1.2 && (f += 5(x-1.2)^2); x < -.3 && (f += 5(x+.3)^2); end
    f
end
"fixed weights: the scale of (E) grows if two nodes merge, so an updated scale would attract the iteration to merging nodes"
function newton(z, target; maxit=60, verbose=false, w=scal(z), mu=.02)
    n = Inf; st = 0.; d = 0.
    for it in 1:maxit
        P, V, S = frame(z); g = w.*(g0(z)-target); n = norm(g); J = (w.*ForwardDiff.jacobian(g0, z))*V
        F = svd(J); d = -V*(F.V[:,1:6]*((F.U[:,1:6]'*g)./F.S[1:6])); nd = norm(d); nd < 1e-9 || (gb = F.V[:,7:8]'*(V'*ForwardDiff.gradient(barrier,z)); nb = norm(gb); d -= V*(F.V[:,7:8]*gb)*min(mu, .5*min(nd,.2)/(nb+1e-30)))
        verbose && (@printf("   it %d |g| %.2e step %.2e last %.2e sv %s\n", it, n, nd, st, string(round.(F.S,sigdigits=2))); flush(stdout))
        (n < 1e-10 || nd < 1e-9) && return z, n, nd, it
        st = min(1., .2/norm(d)); good = false
        for _ in 1:12
            y = retract(z+st*d, P)
            if ok(y) && norm(w.*(g0(y)-target)) < n*(1-.05st); z = y; good = true; break; end
            st *= .4
        end
        good || return z, n, nd, it
    end
    z, n, d isa Number ? d : norm(d), maxit
end
function main()
    zs = [parse.(Float64,split(l)) for l in eachline(ARGS[1])]; rng = MersenneTwister(parse(Int,ARGS[2])); planted = length(ARGS)>4 && ARGS[5]=="planted"; it0 = "v" in ARGS; io = open(ARGS[4],"a"); t0 = time(); n = 0; nz = 0
    while time()-t0 < parse(Float64,ARGS[3])
        z = zs[rand(rng,1:length(zs))]; length(z)==20 && (z = [z; .4randn(rng,2)]); ok(z) || continue
        z, _ = walk(rng, z, rand(rng,0:NW), .05); tg = zeros(8); ds = 0.
        if planted; y, ds = walk(rng, z, 8, .05); tg = g0(y); end
        z, r, nd, it = newton(z, tg; verbose = n<1 && it0); n += 1; A = C15.all_(z); s, m = nodesep(A)
        @printf("%d it %d |g| %.1e step %.1e sep %.1e maxc %.2f minb %.0e dist %.2f\n", n, it, r, nd, s, m, minimum(abs,A.Q.eta), ds); flush(stdout)
        if nd < 1e-7 && r < 1e-7; nz += 1; println(io, Base.join(string.(z)," ")); flush(io); end
    end
    println("runs ",n," zeros ",nz)
end
if abspath(PROGRAM_FILE) == @__FILE__; main(); end
