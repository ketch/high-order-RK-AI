# Orders 18 (K = 7, 40 stages), 19 (K = 8, 44), 21 (K = 10, 53): the six equations of NOTES.md, Section 4, reduced to TWO equations.
# With p_2 = (s-x_3)(s-x_4)...: f_0(b1) = f_1(b1) = 0 means psi(p_1 b1) = psi(s p_1 b1) = 0, and g_1(b1) = g_2(b1) = 0 means psi(p_2 J b1) = psi(s p_2 J b1) = 0.
# For given D, d, a (and x_6, ... if I > 5): two linear equations for the cubic factor of p_2, then a quadratic equation, then x_2. Unknowns: D, d, a, x_1, (x_6, ...).
#   julia e8r.jl K seed seconds out.jsonl [dmin dmax]
include("e8.jl")
"real roots (sorted) of z^3+c[3]z^2+c[2]z+c[1]; nothing if they are not real"
function cub(c)
    c0, c1, c2 = val.(c); T = typeof(c0); p = c1-c2^2/3; q = 2c2^3/27-c2*c1/3+c0; (p < 0 && 4p^3+27q^2 < 0) || return nothing
    r = 2sqrt(-p/3); ph = acos(clamp(3q/(p*r), -one(T), one(T)))/3; z = sort([r*cos(ph-2*T(pi)*k/3)-c2/3 for k in 0:2])
    map(z) do t; for it in 1:(T == BigFloat ? 4 : 2); t -= (((t+c2)*t+c1)*t+c0)/((3t+2c2)*t+c1); end; u = t-(((t+c[3])*t+c[2])*t+c[1])/((3t+2c2)*t+c1); u; end
end
"J^n"
Jn(f, n) = n == 0 ? f : Jn(Jp(f), n-1)
start(D, lev) = (ee = -12*(D+1); z = zero(D); Jn([z, one(D), z, ee/6, -ee/6, ee/20], lev))
"v = (D, d, a, x_1, free nodes); sgn = +-1 root of the quadratic equation; pm: permutation of (3 roots, free nodes) -> x_3, x_4, ...; returns (D, d, a, x_1, ..., x_I) or nothing"
function full(v::Vector{S}, mk::Vector{T}, sgn, pm) where {S,T}
    D, d, a, x1 = v[1:4]; fr = v[5:end]; gx, gw = gauss(T, 13); b1 = Jn(start(D, 0), 3); j1 = Jp(b1)
    M = zeros(S, 5); N = zeros(S, 6)
    for i in 1:13
        y = gx[i]/d; z = 2gx[i]-1; w = gw[i]*(1-gx[i])*(1-gx[i]-a)*prod(1-gx[i]-a*m for m in mk); for q in fr; w = w*(z-(2d*q-1)); end
        wm = w*evalpoly(y, j1); wn = w*evalpoly(y, b1); for k in 1:5; M[k] += wm; N[k] += wn; wm *= z; wn *= z; end; N[6] += wn
    end
    # p = z^3+c2 z^2+c1 z+c0: sum c_j M_j = -M_3, sum c_j M_(j+1) = -M_4; solution A+t*B with t = c2
    dt = M[1]*M[3]-M[2]*M[2]; sol(r1, r2) = ((r1*M[3]-r2*M[2])/dt, (M[1]*r2-M[2]*r1)/dt); A = sol(-M[4], -M[5]); B = sol(-M[3], -M[4])
    al = [N[k+3]+A[2]*N[k+1]+A[1]*N[k] for k in 1:3]; be = [N[k+2]+B[2]*N[k+1]+B[1]*N[k] for k in 1:3]
    q2 = be[2]^2-be[1]*be[3]; q1 = 2al[2]*be[2]-al[1]*be[3]-al[3]*be[1]; q0 = al[2]^2-al[1]*al[3]; dis = q1^2-4q2*q0; val(dis) > 0 || return nothing
    t = -2q0/(q1+sgn*sqrt(dis)); c = S[A[1]+t*B[1], A[2]+t*B[2], t]; z = cub(c); z === nothing && return nothing
    z2 = (al[2]+t*be[2])/(al[1]+t*be[1]); xs = S[[(u+1)/(2d) for u in z]; fr]; S[D; d; a; x1; (z2+1)/(2d); xs[pm]]
end
red(v, mk, sgn, pm) = (w = full(v, mk, sgn, pm); w === nothing ? fill(oftype(v[1], NaN), 2) : eqs(w, mk)[5:6])
perms(n) = n == 1 ? [[1]] : [[q[1:k-1]; n; q[k:end]] for q in perms(n-1) for k in 1:n]
"marks divided by a; K = 9: free"
MKS(K, rng) = K == 9 ? (m = rand(rng, 3); mindist([0; 1; m]) < .05 ? MKS(K, rng) : m) : rand(rng, [parse.(Float64, split(l)[2:end]) for l in eachline("marks.txt") if startswith(l, "$K ")])
function mainr()
    K, sd = parse.(Int, ARGS[1:2]); lim = parse(Float64, ARGS[3]); out = ARGS[4]; dr = length(ARGS) > 5 ? parse.(Float64, ARGS[5:6]) : [.3, 1.5]; BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    NI = Dict(7=>5, 8=>5, 9=>6, 10=>6, 11=>7)[K]; P = perms(NI-2); t0 = time(); cnt = Dict{String,Int}(); nt = 0; n = 0; ok = 0; add(s) = (cnt[s] = get(cnt, s, 0)+1)
    rep() = (@printf("%d samples, %d starts, good %d, %s, %.0f s\n", nt, n, ok, join(["$k $(cnt[k])" for k in sort(collect(keys(cnt)))], ", "), time()-t0); flush(stdout)); nxt = 60.0
    while time()-t0 < lim
        time()-t0 > nxt && (rep(); nxt += max(60.0, lim/20))
        mk = MKS(K, rng); d = dr[1]+(dr[2]-dr[1])*rand(rng); D = rand(rng) < .7 ? -4+8rand(rng) : 3tan(1.5*(2rand(rng)-1)); v0 = [D; d; .2+1.2rand(rng); (-.3 .+ 1.6rand(rng, NI-4)) ./ d]; sg = rand(rng, (-1, 1)); pm = rand(rng, P); nt += 1
        full(v0, mk, sg, pm) === nothing && continue
        n += 1; f(v) = red(v, mk, sg, pm); v, r = lm(f, v0; it=60, pat=6); if !(r < 1e-10); add("no zero"); continue; end
        w = full(v, mk, sg, pm); E = try eqs(w, mk; detail=true) catch; add("error"); continue end; nr = norm(E.r); q = E.sg^2/4-E.pp; Jm = try ForwardDiff.jacobian(f, v) catch e; e isa ERRS ? [NaN;;] : rethrow() end; all(isfinite, Jm) || (add("Jacobian"); continue); sv = svdvals(Jm); dist = mindist([0.0; w[4:end]]); dX = min(abs(E.X), minimum(abs.(w[4:end] .- E.X)))
        s = maximum(abs, w[4:end])*max(1, abs(w[2])) > 8 ? "node far away" : abs(w[2]) > 3 || abs(w[2]) < .1 ? "d" : abs(v[1]+1) < 1e-2 ? "D=-1" : abs(v[1]) < 1e-3 ? "D=0" : (sv[end] < 1e-7*sv[1] || sv[end] < 1e-7) ? "singular" : dist < 1e-4 ? "nodes equal" : dX < 1e-3 ? "X=0 or X=node" : mindist([0.0; v[3]; v[3] .* mk]) < 1e-3 ? "marks" : q <= 0 ? "complex 15',16'" : "good"; add(s)
        good = s == "good"; ok += good
        (good || get(cnt, s, 0) <= 4) && (@printf("%s r %.0e D %.4f d %.4f a %.4f x %s X %.4f disc %.2e dist %.1e %.1e sv %.0e %.0e\n", uppercase(s), nr, w[1], w[2], w[3], round.(w[4:end], digits=4), E.X, q, dist, dX, sv[1], sv[end]); flush(stdout))
        good && open(h -> println(h, "{\"K\":$K,\"mk\":[$(join(mk, ","))],\"v\":[$(join(w, ","))],\"dist\":$dist,\"X\":$(E.X),\"res\":$nr,\"sv\":[$(sv[1]),$(sv[end])],\"sgn\":$sg,\"pm\":[$(join(pm, ","))]}"), out, "a")
    end
    print("end: "); rep()
end
if abspath(PROGRAM_FILE) == joinpath(@__DIR__, "e8r.jl"); mainr(); end
