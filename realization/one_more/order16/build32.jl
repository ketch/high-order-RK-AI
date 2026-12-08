# build32.jl ZFILE LINE OUT [DIGITS] [C2RATIO]: refine the 16 equations in BigFloat, build both halves, join, write the tableau
include("nl32.jl")
"left half with 15 stages, A included; thL from zeta n^2 = 0"
function lefthalf(v::Vector{T}, cs, al) where T
    nod, P, Q = leftlive(v[1:9], cs); x, y, w = nod[1:3]; o = one(T); z = zero(T); XI_, KA, Y_ = T.(RAT[cs]); d = x/XI_; k = KA*d
    H = Half{T}(T[z,al*d,d/2,d,d], [99,4,3], [T[o,z,z,z,z], T[z,z,z,z,o], T[d/6,z,2d/3,d/6,z]], [T[q == 0 ? o : z for q in 0:TOPK], Ev(d), Iv(d)], [T[], T[al*d], T[d/2-d/(8al), d/(8al)], T[d+d/(2al)-2d, -d/(2al), 2d], T[d/6,z,2d/3,d/6]], 0.0)
    add!(H, 4, k, Dv(d,1)+(d-k)/k*D0(T,1), true); r = k/d; a = r^3*(6r^2-15r+10); add!(H, 5, k, Ev(k)-a*Ev(d), true)
    q = T[z,-d,o]; u4 = pmul(T[-k,o], pmul(q, T[-d,2])); Ix = Iv(x); ap(nu, f) = sum(nu[i]*f[i] for i in eachindex(f)); h8 = ap(Ix, T[z;u4])/ap(Ix, u4); add!(H, 5, h8, Ix, true)
    add!(H, 6, x, Ev(x), true); add!(H, 6, y, Ev(y), true); add!(H, 6, w, Iv(w)-P[3]*Iv(x)-Q[3]*Iv(y), true); zr = length(H.rows)
    for i in 3:6; add!(H, 7, nod[i], Ev(nod[i])-P[i]*Ev(x)-Q[i]*Ev(y), true); end
    N = 15; A = zeros(T, N, N); for i in 1:N, j in 1:i-1; A[i,j] = H.A[i][j]; end
    R = pad(H.rows[zr], N); n = A[:,2]; n[2] = 0; s0 = sum(R.*n.*n); thL = s0/(R[5]*n[4]^2); u = inv(1-thL)
    mix!(M, th) = (u = inv(1-th); for i in 1:N; M[i,4] -= th*u*M[i,5]; M[i,5] *= u; end; M[5,:] = (1-th)*M[5,:]+th*M[4,:]; for q in 4:N; M[4,q] = 0; M[5,q] = 0; end; M[5,4] = M[5,4]; M)
    # S A S^-1 with stage 5 := (1-th) stage 5 + th stage 4
    S = Matrix{T}(I, N, N); S[5,4] = thL; S[5,5] = 1-thL; Si = Matrix{T}(I, N, N); Si[5,4] = -thL*u; Si[5,5] = u; A = S*A*Si; rows = [permutedims(pad(r, N))*Si |> vec for r in H.rows]
    for i in 1:N, j in i:N; A[i,j] = 0; end
    R = rows[zr]; n = A[:,2]; zn2 = sum(R.*n.*n)/sum(abs.(R.*n.*n)); HH = Half{T}(H.c, H.ord, rows, H.fun, Vector{T}[], H.res); HH, A, thL, zn2, nod, P, Q
end
function joinall(v::Vector{T}, h, cs, al) where T
    L, A1, thL, zn2, nod, P, Q = lefthalf(v, cs, al); _, G = joinmats(v, cs); H = righthalf(v, h, G, true); c = v[10]; th = h[6]; nl, nr = 15, 17; u = inv(1-th)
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
"Newton's method in BigFloat with 16 chosen unknowns"
function refine(z0, cs, dig)
    z = BigFloat.(z0); f(z) = (q = trees(z[1:NV], z[NV+1:end], cs); [lineq(z[1:NV], cs); q[1]./BigFloat.(S0)]); S0 = trees(z0[1:NV], z0[NV+1:end], cs)[2]
    M = ForwardDiff.jacobian(f, z); w = max.(.1, abs.(z0)); Mf = Float64.(M)*Diagonal(w); Mf = Mf./maximum(abs.(Mf), dims=2); cols = sort(qr(Mf, ColumnNorm()).p[1:size(Mf,1)]); println("unknowns ", cols, " singular values ", round.(svdvals(Mf), sigdigits=2)); last = Inf
    for it in 1:40
        r = f(z); it > 1 && (M = ForwardDiff.jacobian(f, z)); d = -(M[:,cols]\r); m = Float64(maximum(abs.(d)./w[cols])); a = min(1., .2/m); println("  residual ", Float64(maximum(abs.(r))), " step ", m); z[cols] += a*d; m < 10.0^(-dig) && break
    end
    z
end
if abspath(PROGRAM_FILE) == @__FILE__
    fn, ln, out = ARGS[1], parse(Int, ARGS[2]), ARGS[3]; dig = length(ARGS) > 3 ? parse(Int, ARGS[4]) : 110; setprecision(BigFloat, ceil(Int, 3.33*(dig+90))); al = length(ARGS) > 4 ? big(rationalize(parse(Float64, ARGS[5]))) : big(1)//3
    cs, z = readlin(fn)[ln]; z = refine(z, cs, dig+15); A, b, c, d = joinall(z[1:NV], z[NV+1:end], cs, BigFloat(al)); n = length(b); println("consistency ", d.resL, " ", d.resR, " thL ", Float64(d.thL), " zeta n^2 ", Float64(d.zn2), " row sums ", Float64(maximum(abs.(vec(sum(A, dims=2))-c))))
    println("c ", round.(Float64.(c), digits=5)); println("b ", round.(Float64.(b), sigdigits=4)); println("max a ", Float64(maximum(abs.(A))), " moments ", Float64(maximum(abs(sum(b.*c.^k)-big(1)/(k+1)) for k in 0:15)))
    for i in (2,3,4,5,6,7,8,11); abs(b[i]) < big(10.)^(-dig) || error("weight $i"); b[i] = 0; end
    isfile(out) && error("exists"); st(x) = (s = string(round(x, sigdigits=dig)); s)
    open(out, "w") do io
        println(io, "# explicit Runge-Kutta method, 32 stages, order 16 (all rooted trees), numerical, $dig digits"); println(io, "# case $cs ; x w al w3 w4 a4 w5 a5 b5 c D w1 w2 X ka r2 r3 x6 x8 x10 th = ", join([Printf.format(Printf.Format("%.$(dig)e"), a) for a in z], " "))
        for i in 1:n, j in 1:i-1; println(io, "a $i $j ", Printf.format(Printf.Format("%.$(dig)e"), A[i,j])); end; for i in 1:n; println(io, "b $i ", Printf.format(Printf.Format("%.$(dig)e"), b[i])); end
    end
end
