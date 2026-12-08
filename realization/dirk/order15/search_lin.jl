# zeros of the reduced linear system (14 equations, 20 unknowns). usage: search_lin.jl SEED SECONDS OUT [start14.txt]
include("core.jl"); using .C15, LinearAlgebra, Random, ForwardDiff, Printf
lin20(q) = C15.linres([q; zero(eltype(q)); zero(eltype(q))+0.1])
sepn(v) = minimum(abs(v[i]-v[j]) for i in 1:length(v) for j in 1:i-1)
function start(rng)
    u(a,b) = a+(b-a)*rand(rng); n(s) = s*randn(rng)
    [u(.1,1),u(-.2,1.2),u(-.2,1.2),u(-.2,1.2),n(.4),u(-.2,1.2),n(.4),u(-.2,1.2), u(.1,1),n(2),n(.3),u(-.2,1.2),u(-.2,1.2),n(.3),u(-.2,1.2),u(-.2,1.2),n(.4),u(-.2,1.2),n(.4),u(-.2,1.2)]
end
function lm(f, q; maxit=200, tol=1e-11)
    r = f(q); n = norm(r); la = 1e-2
    for it in 1:maxit
        n < tol && return q, n, it
        J = ForwardDiff.jacobian(f, q); all(isfinite, J) || return q, Inf, it
        F = svd(J); g = F.U'*r; ok = false
        for _ in 1:12
            d = -F.V*((F.S./(F.S.^2 .+la^2)).*g); nd = norm(d); nd > .5 && (d *= .5/nd)
            q2 = q+d; r2 = f(q2); n2 = norm(r2)
            if isfinite(n2) && n2 < n; q, r, n = q2, r2, n2; la *= .2; ok = true; break; end
            la = max(la,1e-12)*5
        end
        ok || return q, n, it
    end
    q, n, maxit
end
function start14(rng, tab)                                                # halves of the 20-stage methods of order 14 with two more stages
    v = tab[rand(rng,1:length(tab))]; w = tab[rand(rng,1:length(tab))]; u() = -.2+1.4rand(rng); s = rand(rng)<.5 ? 0. : .05
    [v[1:6]+s*randn(rng,6); .5randn(rng); u(); w[7:16]+s*randn(rng,10); .5randn(rng); u()]
end
EE(q) = C15.linres([q; zero(eltype(q)); zero(eltype(q))+0.1])[1:5]
function main()
    tab = length(ARGS)>3 ? [parse.(Float64,split(l)) for l in eachline(ARGS[4])] : nothing
    rng = MersenneTwister(parse(Int,ARGS[1])); t0 = time(); n = 0; nz = 0; io = open(ARGS[3],"a"); best = Float64[]
    while time()-t0 < parse(Float64,ARGS[2])
        n += 1; q = tab === nothing ? start(rng) : start14(rng,tab); q, r, it = lm(EE, q; maxit=30); r < 1e-9 || continue
        q, r, it = lm(lin20, q); push!(best, r)
        if r < 1e-10
            A = C15.all_([q; .1; .1]); nd = C15.nodes(A); sv = svdvals(ForwardDiff.jacobian(lin20,q)); ind = [1:8; 13:19]   # without k3,k4-dependent nodes
            s = sepn([0.; A.L.x[5:11]; A.xm; 1 .- A.R.x[[1;5:11]]]); nz += 1
            @printf("%d it %d res %.0e sep %.1e g %.1e maxnode %.2f  sv14 %.1e sv15 %.1e\n", n, it, r, s, A.g, maximum(abs,nd), sv[14], sv[15]); flush(stdout)
            s > 1e-3 && (println(io, Base.join(string.(q)," ")); flush(io))
        end
    end
    println("starts ",n," zeros ",nz," best nonzero ", sort(filter(x->x>1e-10,best))[1:min(end,5)], " median ", sort(best)[(end+1)÷2])
end
if abspath(PROGRAM_FILE) == @__FILE__; main(); end
