# blib.jl: right half (I alpha, 17 reflected stages, then the middle stages), join by Lemma B, output.  Half, add!, gsolve, pair: o16.jl (copy of ../../one_more/order17b/o16.jl)
include("o16.jl"); nrm(f) = f/sqrt(sum(abs2, f)); include("live39.jl"); include("elim.jl"); include("live.jl"); const TB = BigFloat
const BigT = Union{BigFloat,ForwardDiff.Dual{<:Any,BigFloat}}
BB(g::Vector{T}, f::Vector{T}, c) where T <: BigT = (h = T[g[i]/c^(i-1) for i in eachindex(g)]; pair(h, f))
apf(nu, g) = sum(nu[i]*g[i] for i in 1:min(length(g), length(nu)))
"least-norm Newton iteration; rows of f are combined with the left singular vectors (rank rk)"
function refine(f, u, rk, DIG)
    S = svd(Float64.(ForwardDiff.jacobian(f, u))); println("singular values ", round.(S.S, sigdigits=3)); W = TB.(S.U[:,1:rk])'
    for it in 1:40; M = W*ForwardDiff.jacobian(f, u); d = -M'*((M*M')\(W*f(u))); u += d; n = Float64(norm(d)); println("  step ", n); n < 10.0^(-DIG-60) && return u; n > 1 && error("diverges"); end; error("no convergence")
end
"solution of A x = b of known rank rk"
function lsq(A, b, rk); F = svd(Float64.(A)); V = TB.(F.V[:,1:rk]); B = A*V; B = B; y = (B'*B)\(B'*b); r = B*y-b; Float64(norm(r)) < 1e-40*(1+Float64(norm(b))) || error("inconsistent functional ", Float64(norm(r))); V*y; end
"right half: stages 1'..17', 18'..21' (functionals p1..p4, nodes y1..y4), optional stage 22' (functional l5, node y5)"
function righthalf18(S, W, h, w1, w2; th=zero(TB), l5=nothing, y5=nothing)
    c, D = S.c, S.D; o = one(TB); z = zero(TB); v0, om = vom(D); r2, r3, x6, x8, x10 = h; mono(a) = [zeros(TB, a); o]; FN = [TB[pair(mono(a), v)/c^a for a in 0:TOPK] for v in W.V]; Fam = [om, tm(om), tm(tm(om)), Jp(om), v0]; MM = TB[apf(n, g) for g in Fam, n in FN]
    fun(vals) = (x = lsq(MM, TB.(vals), 4); sum(x[i]*FN[i] for i in 1:5)); say(s) = println("  ", s, ": node ", round(Float64(1-c*H.c[end]), digits=6), " consistency ", H.res, " equal nodes ", JORD[])
    H = rightopen(r2, r3, true); d1, d2, d3 = Dv(o,1), Dv(o,2), Dv(o,3); o1, o2, o3 = D0(TB,1), D0(TB,2), D0(TB,3); g = 12D*(D+1); x7, x9, x11 = partner(D, x6), partner(D, x8), partner(D, x10)
    add!(H, 4, x6, d1+(1-x6)/x6*o1, true); add!(H, 5, x7, d1+D*o1, true); add!(H, 5, x8, (1-x9)*d2-x9*D*o2, true); add!(H, 6, x9, d2+D*o2, true); add!(H, 6, x10, (1-x11)*d3-x11*D*o3-x11*g*o1, true); add!(H, 7, x11, d3+D*o3+g*o1, true)
    Sd = dualbasis(D); fn(y) = (q = Sd*y; TB[k == 0 || k > 7 ? 0 : q[k] for k in 0:TOPK]); for w in (w1, w2); add!(H, 7, w, fn(TB[0,0,0,1,w,w^2,0]), true); end; say("13'")
    y = pmul(TB[w1*w2, -w1-w2, 1], v0); n14 = fun([0,0,0,0,1]); p0 = apf(n14, tm(y))/apf(n14, y); add!(H, 8, p0, n14, true); say("14'"); for ta in W.ta; a = (1-ta)/c; add!(H, 8, a, fun([1,a,a^2,0,0]), true); say("15', 16'"); end
    kk = TB[apf(n, g) for g in (om, tm(om), Jp(om), v0), n in FN]; x17 = lsq(kk, TB[0,0,1,0], 4); add!(H, 8, (1-W.Xp)/c, sum(x17[i]*FN[i] for i in 1:5), true); say("17'"); nb(p) = (pn = p/maximum(abs.(p)); TB[pair(mono(a), pn)/c^a for a in 0:TOPK])
    for i in 1:4; add!(H, 9, (1-W.y[i])/c, nb(W.P[i]), true); say("$(17+i)'"); end; l5 === nothing || (add!(H, 9, (1-y5)/c, nb(l5), true); say("22'"))
    n = length(H.c); A = zeros(TB, n, n); for i in 1:n, j in 1:i-1; A[i,j] = c*H.A[i][j]; end; kmin = l5 === nothing ? 8 : 9; R = [i for i in eachindex(H.ord) if H.ord[i] >= kmin]; Wr = reduce(vcat, [permutedims(pad(H.rows[r], n)) for r in R])
    if th != 0; Sm = Matrix{TB}(I, n, n); Sm[5,4] = th; Sm[5,5] = 1-th; Si = inv(Sm); Si = TB[(abs(Si[i,j]) < 1e-60 ? z : Si[i,j]) for i in 1:n, j in 1:n]; A = Sm*A*Si; Wr = Wr*Si; for i in 1:n, j in i:n; A[i,j] = 0; end; end
    A, Wr, [TB[H.fun[r][a+1]*c^a for a in 0:TOPK] for r in R], TB[1-c*x for x in H.c], (p0=p0, res=H.res)
end
"f_i in P_q dual to the right rows (Wr[r,:], functional fu[r] on s^0..s^q); least-norm if fewer rows than q+1.  Result: coefficients [l+1, i] in s"
function dualpol(Wr, fu, q); M = TB[f[l+1] for f in fu, l in 0:q]; M'*((M*M')\Wr); end
"join: left (A1, c1) with live stages lv (others: entries 0), right (RA, F, y) in reflected order; returns A, b, c, rho, eta"
function joinhalves(A1, c1, lv, RA, F, yr; kmax)
    nl, nr = length(c1), length(yr); o = one(TB); F = F[:,nr:-1:1]; yr = yr[nr:-1:1]; A2 = TB[RA[nr+1-j,nr+1-i] for i in 1:nr, j in 1:nr]; nd = c1[lv]; N = length(nd); B = BE(TB); m = TB[sum(F[l,i]*B[l,k] for l in axes(F, 1)) for i in 1:nr, k in 1:kmax+1]; V = TB[x^k for k in 0:N-1, x in nd]
    Xx = gsolve(V, TB[m[i,k+1]-yr[i]*m[i,k] for k in 1:N, i in 1:nr]); rho = zeros(TB, nr, nl); for i in 1:nr, a in 1:N; rho[i,lv[a]] = Xx[a,i]/(nd[a]-yr[i]); end; println("higher moments of the join ", Float64(maximum(abs(sum(Xx[a,i]*nd[a]^(k-1) for a in 1:N)-(m[i,k+1]-yr[i]*m[i,k])) for i in 1:nr, k in N+1:kmax)))
    Y = gsolve(V, TB[m[i,k+1]/k-sum((A2[i,j]*m[j,k] for j in 1:i-1), init=zero(TB)) for k in 1:N, i in 1:nr]); la = zeros(TB, nr, nl); la[:,lv] = permutedims(Y); a21 = la+A2*rho-rho*A1; b0 = gsolve(V, reshape(TB[o/k-sum(m[:,k]) for k in 1:N], N, 1))[:,1]; b1 = vec(sum(rho, dims=1)); b1[lv] += b0; eta = TB[ones(TB, nl); [m[i,1]-sum(rho[i,:]) for i in 1:nr]]
    n = nl+nr; A = [A1 zeros(TB, nl, nr); a21 A2]; TB[A[i,j]*eta[j]/eta[i] for i in 1:n, j in 1:n], [b1; ones(TB, nr)].*eta, [c1; yr], rho, eta
end
function report(A, b, c, dead); n = length(b); println("stages ", n, " row sums ", Float64(maximum(abs.(vec(sum(A, dims=2))-c))), " max a ", Float64(maximum(abs.(A))), " max b ", Float64(maximum(abs.(b))), " min b ", Float64(minimum(abs.(b[setdiff(1:n, dead)]))), " b on the dead stages ", Float64(maximum(abs.(b[dead]))), " smallest node distance ", Float64(minimum(abs(c[i]-c[j]) for i in 1:n for j in 1:i-1 if abs(c[i]-c[j]) > 1e-60)))
    println("c ", round.(Float64.(c), digits=5)); println("b ", round.(Float64.(b), sigdigits=3)); println("moments ", [round(Float64(abs(sum(b.*c.^k)-one(TB)/(k+1))), sigdigits=2) for k in 0:20]); end
function store(file, A, b, head, DIG); isfile(file) && error("exists"); n = length(b); fm(x) = Printf.format(Printf.Format("%.$(DIG)e"), x); open(file, "w") do io; for h in head; println(io, "# ", h); end; for i in 1:n, j in 1:i-1; println(io, "a $i $j ", fm(A[i,j])); end; for i in 1:n; println(io, "b $i ", fm(b[i])); end; end; end
