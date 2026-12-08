# build31.jl LINFILE words K SEED: tableau with 31 stages from linear solution K and random hidden parameters; words of length <= 16
# build31.jl LINFILE ZFILE LINE OUT [DIGITS]: refine the eight tree equations and write the method
include("nl31.jl")
"left half with 14 stages, A included; thL from zeta n^2 = 0"
function lefthalf(v::Vector{T}, cs, al) where T
    nod, P, Q = leftlive(v[1:6], cs); x, y, w = nod[1:3]; o = one(T); z = zero(T); XI_, KA, Y_ = T.(RAT[cs]); d = x/XI_; k = KA*d
    H = Half{T}(T[z,al*d,d/2,d,d], [99,4,3], [T[o,z,z,z,z], T[z,z,z,z,o], T[d/6,z,2d/3,d/6,z]], [T[q == 0 ? o : z for q in 0:TOPK], Ev(d), Iv(d)], [T[], T[al*d], T[d/2-d/(8al), d/(8al)], T[d+d/(2al)-2d, -d/(2al), 2d], T[d/6,z,2d/3,d/6]], 0.0)
    add!(H, 4, k, Dv(d,1)+(d-k)/k*D0(T,1), true); r = k/d; a = r^3*(6r^2-15r+10); add!(H, 5, k, Ev(k)-a*Ev(d), true)
    q = T[z,-d,o]; u4 = pmul(T[-k,o], pmul(q, T[-d,2])); Ix = Iv(x); ap(nu, f) = sum(nu[i]*f[i] for i in eachindex(f)); h8 = ap(Ix, T[z;u4])/ap(Ix, u4); add!(H, 5, h8, Ix, true)
    add!(H, 6, x, Ev(x), true); add!(H, 6, y, Ev(y), true); add!(H, 6, w, Iv(w)-P[3]*Iv(x)-Q[3]*Iv(y), true); zr = length(H.rows)
    for i in 3:5; add!(H, 7, nod[i], Ev(nod[i])-P[i]*Ev(x)-Q[i]*Ev(y), true); end
    N = 14; A = zeros(T, N, N); for i in 1:N, j in 1:i-1; A[i,j] = H.A[i][j]; end
    R = pad(H.rows[zr], N); n = A[:,2]; n[2] = 0; s0 = sum(R.*n.*n); thL = s0/(R[5]*n[4]^2); u = inv(1-thL)
    # S A S^-1 with stage 5 := (1-th) stage 5 + th stage 4
    S = Matrix{T}(I, N, N); S[5,4] = thL; S[5,5] = 1-thL; Si = Matrix{T}(I, N, N); Si[5,4] = -thL*u; Si[5,5] = u; A = S*A*Si; rows = [permutedims(pad(r, N))*Si |> vec for r in H.rows]
    for i in 1:N, j in i:N; A[i,j] = 0; end
    R = rows[zr]; n = A[:,2]; zn2 = sum(R.*n.*n)/sum(abs.(R.*n.*n)); HH = Half{T}(H.c, H.ord, rows, H.fun, Vector{T}[], H.res); HH, A, thL, zn2, nod, P, Q
end
function joinall(v::Vector{T}, h, cs, al) where T
    L, A1, thL, zn2, nod, P, Q = lefthalf(v, cs, al); G = mid31(v, cs); H = right31(v, h, G, true); c = v[7]; th = h[6]; nl, nr = 14, 17; u = inv(1-th)
    S = Matrix{T}(I, nr, nr); S[5,4] = th; S[5,5] = 1-th; Si = Matrix{T}(I, nr, nr); Si[5,4] = -th*u; Si[5,5] = u; RA = zeros(T, nr, nr); for i in 1:nr, j in 1:i-1; RA[i,j] = c*H.A[i][j]; end; RA = S*RA*Si
    for i in 1:nr, j in i:nr; RA[i,j] = 0; end
    rr = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; W = reduce(vcat, [permutedims(pad(H.rows[r], nr))*Si for r in rr]); M = T[H.fun[r][k+1]*c^k for r in rr, k in 0:7]; F = gsolve(M, W)[:, nr:-1:1]
    y = T[1-c*q for q in H.c][nr:-1:1]; A2 = T[RA[nr+1-j, nr+1-i] for i in 1:nr, j in 1:nr]; B = BE(T); m = T[sum(F[l,i]*B[l,k] for l in 1:8) for i in 1:nr, k in 1:9]
    rho = zeros(T, nr, nl); a21 = zeros(T, nr, nl)
    for i in 1:nr; g, = comb(L, 7, T[m[i,k+1]-y[i]*m[i,k] for k in 1:8]); for j in 1:nl; rho[i,j] = g[j]/(L.c[j]-y[i]); end; end
    for i in 1:nr; la, = comb(L, 7, T[m[i,k+1]/k-sum((A2[i,j]*m[j,k] for j in 1:i-1), init=zero(T)) for k in 1:8]); a21[i,:] = la+[sum((A2[i,l]*rho[l,j] for l in 1:i-1), init=zero(T)) for j in 1:nl]-A1'*rho[i,:]; end
    eta = T[ones(T, nl); [m[i,1]-sum(rho[i,:]) for i in 1:nr]]; b, = comb(L, 7, T[one(T)/k-sum(m[:,k]) for k in 1:8]); b = T[b+vec(sum(rho, dims=1)); ones(T, nr)]
    n = nl+nr; A = zeros(T, n, n); A[1:nl,1:nl] = A1; A[nl+1:n,1:nl] = a21; A[nl+1:n,nl+1:n] = A2; AA = T[A[i,j]*eta[j]/eta[i] for i in 1:n, j in 1:n]
    AA, b.*eta, [L.c; y], (thL=thL, zn2=zn2, resL=L.res, resR=H.res)
end
function refine8(v, h0, G, dig)
    h = BigFloat.(h0); s = BigFloat.(tree8(v, h, G)[2])
    for it in 1:60; r = tree8(v, h, G)[1]./s; M = ForwardDiff.jacobian(h->tree8(v, h, G)[1]./s, h); d = -(M\r); m = Float64(maximum(abs.(d))); println("  residual ", Float64(maximum(abs.(r))), " step ", m); h += min(1., .1/m)*d; m < 10.0^(-dig) && return h; end; error("no convergence")
end
function refine9(v, cs, dig); for it in 1:20; d = ForwardDiff.jacobian(z->eq9(z, cs), v)\eq9(v, cs); v = v-d; maximum(abs.(d)) < big(10.)^(-dig) && return v; end; error("linear part"); end
if abspath(PROGRAM_FILE) == @__FILE__
    wd = ARGS[2] == "words"; dig = !wd && length(ARGS) > 4 ? parse(Int, ARGS[5]) : 110; setprecision(BigFloat, ceil(Int, 3.33*(dig+120))); rng = MersenneTwister(wd ? parse(Int, ARGS[4]) : 1)
    q = wd ? nothing : split(readlines(ARGS[2])[parse(Int, ARGS[3])]); k = parse(Int, wd ? ARGS[3] : q[1]); cs, v = readl(ARGS[1])[k]; v = refine9(v, cs, dig+40); G = mid31(v, cs); h = wd ? BigFloat.(sample8(rng)) : refine8(v, parse.(BigFloat, q[2:end]), G, dig+20)
    A, b, c, d = joinall(v, h, cs, big(1)/3); n = length(b); println("stages ", n, " consistency right ", d.resR, " zeta n^2 ", Float64(d.zn2), " row sums ", Float64(maximum(abs.(vec(sum(A, dims=2))-c))), " max a ", Float64(maximum(abs.(A))), " max b ", Float64(maximum(abs.(b)))); println("c ", round.(Float64.(c), digits=5)); println("b ", round.(Float64.(b), sigdigits=3))
    if wd
        lev = [(ones(BigFloat, n), [big(1.)])]; for len in 0:16; global lev; println("length ", len, " words ", length(lev), " largest relative error ", Float64(maximum(abs(dot(b, x)/sum(p[i]/i for i in eachindex(p))-1) for (x, p) in lev))); lev = [y for (x, p) in lev for y in ((A*x, Jp(p)), (c.*x, [big(0.); p]))]; length(lev) > 4096 && (lev = lev[randperm(rng, length(lev))[1:4096]]); end
    else
        for i in (2,3,4,5,6,7,8,11); abs(b[i]) < big(10.)^(-dig) || error("weight $i"); b[i] = 0; end; out = ARGS[4]; isfile(out) && error("exists"); fm(x) = Printf.format(Printf.Format("%.$(dig)e"), x)
        open(out, "w") do io; println(io, "# explicit Runge-Kutta method, $n stages, order 16 (all rooted trees), numerical, $dig digits"); println(io, "# case $cs ; x w al w3 w4 a4 c D X | r2 r3 x6 x8 x10 th w' w'' = ", join(fm.([v; h]), " ")); for i in 1:n, j in 1:i-1; println(io, "a $i $j ", fm(A[i,j])); end; for i in 1:n; println(io, "b $i ", fm(b[i])); end; end
    end
end
