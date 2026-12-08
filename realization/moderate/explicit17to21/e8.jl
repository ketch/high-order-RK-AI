# Orders 18 (K = 7, 40 stages), 19 (K = 8, 44 stages), 21 (K = 10, 53 stages; chain of 6): e = 8, opening I alpha, free stages of orders 7, 7, 8, 8, 8, 8, w = 4, chain of 5.    NOTES.md, Section 4.
# U(8) before the chain = <b1, b2, b3, b4>, b1 = J^2 om, b2 = (s-X) J om, b3 = s^2 om - sg s om + pp om - th J om, b4 arbitrary.
# f_k(b) = psi(p_k b), g_k(b) = psi(p_k J b). The chain needs: F0 = f_0, F1 = g_1, F_i = g_i + sum_{0<k<i} z_ik f_k (i = 2, 3, 4) vanish on U(8).
# X, sg, pp, th, z_ik are eliminated: 6 equations for D, d, a, x_1..x_5.     julia e8.jl K seed seconds out.jsonl
using LinearAlgebra, ForwardDiff, Random, Printf
val(x) = x; val(x::ForwardDiff.Dual) = val(ForwardDiff.value(x))
const GC = Dict{Any,Any}()
function gauss(T, n)
    get!(GC, (T, n, T == BigFloat ? precision(BigFloat) : 0)) do
        x = zeros(T, n); w = zeros(T, n)
        for i in 1:n
            z = T(cos(pi*(i-0.25)/(n+0.5))); dp = zero(T)
            for it in 1:60; p0 = one(T); p1 = z; for k in 1:n-1; p0, p1 = p1, ((2k+1)*z*p1-k*p0)/(k+1); end; dp = n*(z*p1-p0)/(z^2-1); s = p1/dp; z -= s; abs(s) < 10*eps(T) && break; end
            x[i] = (1+z)/2; w[i] = 1/((1-z^2)*dp^2)
        end
        (x, w)
    end
end
Jp(f) = [zero(f[1]); [f[i]/i for i in eachindex(f)]]
mulx(f, x) = [(i > 1 ? f[i-1] : zero(f[1]))-(i <= length(f) ? x*f[i] : zero(f[1])) for i in 1:length(f)+1]
padd(a, b, c) = [(i <= length(a) ? a[i] : zero(a[1]))+c*(i <= length(b) ? b[i] : zero(b[1])) for i in 1:max(length(a), length(b))]
const BV = randn(MersenneTwister(99), 5, 2)
function eqs(v::Vector{S}, mk::Vector{T}; detail=false) where {S,T}
    D, d, a = v[1:3]; I = length(v)-3; x = v[4:end]; gx, gw = gauss(T, 13); n = 13; y = S[q/d for q in gx]; sc = one(T)
    W = S[gw[i]*gx[i]/gx[i]*(1-gx[i])*(1-gx[i]-a)*prod(1-gx[i]-a*m for m in mk) for i in 1:n]                     # 1-d y = 1-gx
    P = zeros(S, n, I); for i in 1:n; q = W[i]; for k in I:-1:1; P[i, k] = q; q *= (y[i]-x[k])*d; end; W[i] = q; end           # P[:, k] = weight p_k, W = weight p_0 (scaled)
    f(k, b) = (s = zero(S); for i in 1:n; s += (k == 0 ? W[i] : P[i, k])*evalpoly(y[i], b); end; s); nb(b) = sqrt(sum(val(evalpoly(y[i], b))^2*gw[i] for i in 1:n)); nf = [sqrt(sum(val(k == 0 ? W[i] : P[i, k])^2/gw[i] for i in 1:n)) for k in 0:I]
    ee = -12*(D+1); v0 = S[0, 1, 0, ee/6, -ee/6, ee/20]; om = Jp(v0); Jo = Jp(om); b1 = Jp(Jo); g(k, b) = d*f(k, Jp(b)); r = S[]
    # With u = J om: (x_1-X) f_1(J u) = 0. Branch A: f_1(b1) = 0 and then g_2(b1) = 0, z21 from b2. (Branch B, X = x_1, needs one more condition and is not used.)
    dl = (D+1)/sqrt(1+(D+1)^2); sJ = mulx(Jo, zero(S)); X = f(0, sJ)/f(0, Jo); b2 = padd(sJ, Jo, -X); push!(r, f(0, b1)/(nf[1]*nb(b1)), 5*g(1, b1)/(nf[2]*nb(b1)), f(1, b1)/(nf[2]*nb(b1)), 5*g(2, b1)/(nf[3]*nb(b1))); z21 = -g(2, b2)/f(1, b2)
    F2(b) = g(2, b)+z21*f(1, b)
    so = mulx(om, zero(S)); s2 = mulx(so, zero(S)); B = [so, om, Jo]; Fs = (b -> f(0, b), b -> g(1, b), F2); c = S[F(b) for F in Fs, b in B] \ S[F(s2) for F in Fs]; b3 = padd(padd(padd(s2, so, -c[1]), om, -c[2]), Jo, -c[3])
    bb = (b1, b2, b3); z3 = -(S[f(k, b) for b in (b1, b3), k in 1:2] \ S[g(3, b) for b in (b1, b3)]); F3(b) = g(3, b)+z3[1]*f(1, b)+z3[2]*f(2, b); push!(r, 5*F3(b2)/((nf[4]+abs(val(z3[1]))*nf[2]+abs(val(z3[2]))*nf[3])*nb(b2))/dl/dl)
    z4 = -(S[f(k, b) for b in bb, k in 1:3] \ S[g(4, b) for b in bb]); F4(b) = g(4, b)+z4[1]*f(1, b)+z4[2]*f(2, b)+z4[3]*f(3, b)
    C = [S[zeros(S, j); d^j] for j in 1:5]; C = [j == 1 ? C[1] : j == 2 ? padd(C[2], C[1], -one(T)) : j == 3 ? padd(padd(C[3], C[2], -T(8)/5), C[1], T(3)/5) : j == 4 ? padd(padd(padd(C[4], C[3], -T(2)), C[2], T(6)/5), C[1], -T(1)/5) : padd(padd(padd(padd(C[5], C[4], -T(16)/7), C[3], T(12)/7), C[2], -T(16)/35), C[1], T(1)/35) for j in 1:5]
    # orthonormalize b1, b2, b3, C (inner product on [0,1/d]); otherwise the determinant also vanishes if a combination of b1, b2, b3 has degree <= 5 (false zeros)
    Q = Vector{S}[]; va(b) = S[sqrt(gw[i])*evalpoly(y[i], b) for i in 1:n]; QV = Vector{S}[]
    for b in (b1, b2, b3, C...); q = S[i <= length(b) ? b[i] : zero(S) for i in 1:9]; q = q ./ sqrt(sum(abs2, va(q))); for t in 1:2; z = va(q); for k in eachindex(Q); h = dot(QV[k], z); q = q .- h .* Q[k]; z = z .- h .* QV[k]; end; q = q ./ sqrt(sum(abs2, z)); end; push!(Q, q); push!(QV, va(q)); end
    C = Q[4:8]
    M = S[F(b) for F in (Fs..., F3, F4), b in C]; for i in 1:5; s = sqrt(sum(abs2, val.(M[i, :]))); M[i, :] ./= s; end
    h = lu(M) \ S.(T.(BV[:, 1])); push!(r, inv(dot(T.(BV[:, 2]), h)))
    detail ? (r=r, D=D, d=d, a=a, x=x, X=X, sg=c[1], pp=-c[2], th=c[3], z21=z21, z3=z3, z4=z4, M=M, b=bb, C=C, h=h) : r
end
const ERRS = Union{SingularException, DomainError, LAPACKException, ArgumentError}
safe(f, v) = try q = f(v); all(isfinite, q) ? q : nothing catch e; e isa ERRS ? nothing : rethrow() end
function lm(f, v; it=200, tol=1e-13, wmin=.1, la=1e-2, pat=10)
    r = safe(f, v); r === nothing && return v, Inf; n = norm(r); slow = 0
    for k in 1:it
        M = try ForwardDiff.jacobian(f, v) catch e; e isa ERRS ? (return v, Inf) : rethrow() end; all(isfinite, M) || return v, Inf; w = max.(wmin, abs.(v)); F = try svd(M*Diagonal(w)) catch; return v, Inf end; ur = F.U'*r; done = false
        for q in 1:12
            s = -w.*(F.V*(F.S.*ur./(F.S.^2 .+ la*n))); m = maximum(abs.(s./w)); m > .5 && (s *= .5/m); t = safe(f, v+s); nn = t === nothing ? Inf : norm(t)
            if nn < n; slow = nn > .95n ? slow+1 : 0; v = v+s; r = t; n = nn; la = max(la/5, 1e-14); done = true; break; end
            la = max(la*6, 1e-10)
        end
        (!done || slow > pat || maximum(abs, v) > 40) && break
        n < tol && break
    end
    v, n
end
mindist(L) = minimum(abs(L[i]-L[j]) for i in eachindex(L) for j in 1:i-1)
function main()
    K, sd = parse.(Int, ARGS[1:2]); lim = parse(Float64, ARGS[3]); out = ARGS[4]; BLAS.set_num_threads(1); rng = MersenneTwister(sd); MK = [parse.(Float64, split(l)[2:end]) for l in eachline("marks.txt") if startswith(l, "$K ")]; t0 = time(); n = 0; nz = 0; ok = 0; best = fill(Inf, 8); NI = Dict(7=>5, 8=>5, 10=>6, 11=>7)[K]
    while time()-t0 < lim
        mk = rand(rng, MK); d = .3+1.2rand(rng); v0 = [-3+5rand(rng); d; .2+.9rand(rng); (-.15 .+ 1.3rand(rng, NI)) ./ d]; f(v) = eqs(v, mk); v, r = lm(f, v0); n += 1; r < maximum(best) && (best[argmax(best)] = r)
        if r < 1e-11
            nz += 1; E = eqs(v, mk; detail=true); q = E.sg^2/4-E.pp; sv = svdvals(ForwardDiff.jacobian(f, v)); dist = mindist([0.0; 1.0; v[4:end]; E.X; q > 0 ? [E.sg/2-sqrt(q), E.sg/2+sqrt(q)] : Float64[]]); good = q > 0 && sv[end] > 1e-7*sv[1] && dist > 1e-4 && abs(v[1]+1) > 1e-3 && abs(v[1]) > 1e-3 && mindist([0.0; v[3]; v[3] .* mk]) > 1e-3 && .05 < abs(v[2]) < 8
            ok += good; (nz <= 25 || good) && (@printf("%s r %.0e D %.4f d %.4f a %.4f x %s X %.4f disc %.2e dist %.1e sv %.0e %.0e\n", good ? "GOOD" : "-", r, v[1], v[2], v[3], round.(v[4:end], digits=4), E.X, q, dist, sv[1], sv[end]); flush(stdout))
            good && open(h -> println(h, "{\"K\":$K,\"mk\":[$(join(mk, ","))],\"v\":[$(join(v, ","))],\"dist\":$dist}"), out, "a")
        end
        n % 20000 == 0 && (@printf("%d starts, zeros %d, good %d, best %s, %.0f s\n", n, nz, ok, join([@sprintf("%.0e", b) for b in sort(best)], " "), time()-t0); flush(stdout))
    end
    @printf("end: %d starts, zeros %d, good %d, best %s, %.0f s\n", n, nz, ok, join([@sprintf("%.0e", b) for b in sort(best)], " "), time()-t0)
end
if abspath(PROGRAM_FILE) == @__FILE__; main(); end
