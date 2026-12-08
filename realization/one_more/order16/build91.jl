# build91.jl ZFILE LINE OUT [DIGITS]: refine join and tree equations in BigFloat, build both halves, join, write the tableau (31 or 32 stages)
include("nl91.jl")
mixmat(::Type{T}, N, i, th) where T = (S = Matrix{T}(I, N, N); S[i+1,i] = th; S[i+1,i+1] = 1-th; Si = Matrix{T}(I, N, N); Si[i+1,i] = -th/(1-th); Si[i+1,i+1] = inv(1-th); (S, Si))
"left half in the variable t, with the two mixings (stages 4,5 and 6,7) that make zeta1 n^2 = zeta2 n^2 = 0"
function leftmixed(u::Vector{T}, al::T) where T
    H, rs, nod, t, sd = lefthalf91(u, al); N = length(H.c); A = zeros(T, N, N); for i in 1:N, j in 1:i-1; A[i,j] = sd*H.A[i][j]; end; rows = [pad(r, N) for r in H.rows]; n = A[:,2]; n[2] = 0; zs = [i for i in eachindex(H.ord) if H.ord[i] == 6][2:3]
    M = T[rows[z][k]*(k == 5 ? n[4]^2 : (n[6]-n[7])^2) for z in zs, k in (5,7)]; b = reshape(T[sum(rows[z].*n.*n) for z in zs], 2, 1); th = gsolve(M, b)
    S1, I1 = mixmat(T, N, 4, th[1]); S2, I2 = mixmat(T, N, 6, th[2]); A = S2*S1*A*I1*I2; rows = [vec(permutedims(r)*I1*I2) for r in rows]; for i in 1:N, j in i:N; A[i,j] = 0; end
    n = A[:,2]; n[2] = 0; zn = [Float64(sum(rows[z].*n.*n)/sum(abs.(rows[z].*n.*n))) for z in zs]; Half{T}(T[sd*c for c in H.c], H.ord, rows, [T[f[k+1]*sd^k for k in 0:TOPK] for f in H.fun], Vector{T}[], 0.), A, th, zn, maximum(rs)
end
function joinall(v::Vector{T}, h::Vector{T}, al::T) where T
    L, A1, thL, zn, rL = leftmixed(v[1:nleft(v)], al); J = joined(v); H = right17(v, h, J, true); c = J[5][1]; nl, nr = length(L.c), 17; S, Si = mixmat(T, nr, 4, h[6]); RA = zeros(T, nr, nr); for i in 1:nr, j in 1:i-1; RA[i,j] = c*H.A[i][j]; end; RA = S*RA*Si; for i in 1:nr, j in i:nr; RA[i,j] = 0; end
    rr = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; W = reduce(vcat, [permutedims(pad(H.rows[r], nr))*Si for r in rr]); M = T[H.fun[r][k+1]*c^k for r in rr, k in 0:7]; F = gsolve(M, W)[:, nr:-1:1]; rR = H.res
    y = T[1-c*q for q in H.c][nr:-1:1]; A2 = T[RA[nr+1-j, nr+1-i] for i in 1:nr, j in 1:nr]; B = BE(T); m = T[sum(F[l,i]*B[l,k] for l in 1:8) for i in 1:nr, k in 1:9]; rho = zeros(T, nr, nl); a21 = zeros(T, nr, nl)
    for i in 1:nr; g, = comb(L, 7, T[m[i,k+1]-y[i]*m[i,k] for k in 1:8]); for j in 1:nl; rho[i,j] = g[j]/(L.c[j]-y[i]); end; end
    for i in 1:nr; la, = comb(L, 7, T[m[i,k+1]/k-sum((A2[i,j]*m[j,k] for j in 1:i-1), init=zero(T)) for k in 1:8]); a21[i,:] = la+[sum((A2[i,l]*rho[l,j] for l in 1:i-1), init=zero(T)) for j in 1:nl]-A1'*rho[i,:]; end
    eta = T[ones(T, nl); [m[i,1]-sum(rho[i,:]) for i in 1:nr]]; b, = comb(L, 7, T[one(T)/k-sum(m[:,k]) for k in 1:8]); b = T[b+vec(sum(rho, dims=1)); ones(T, nr)]
    n = nl+nr; A = zeros(T, n, n); A[1:nl,1:nl] = A1; A[nl+1:n,1:nl] = a21; A[nl+1:n,nl+1:n] = A2; T[A[i,j]*eta[j]/eta[i] for i in 1:n, j in 1:n], b.*eta, [L.c; y], (thL=thL, zn=zn, resL=rL, resR=rR)
end
function refine(z0, nv, dig; verbose=true)
    z = BigFloat.(z0); S0 = trees91(z0[1:nv], z0[nv+1:end])[2]; f(z) = [eqs(z[1:nv]); trees91(z[1:nv], z[nv+1:end])[1]./BigFloat.(S0)]; w = max.(.1, abs.(z0)); cols = Int[]
    for it in 1:60
        r = f(z); M = ForwardDiff.jacobian(f, z); if it == 1; Mf = Float64.(M)*Diagonal(w); Mf = Mf./maximum(abs.(Mf), dims=2); cols = sort(qr(Mf, ColumnNorm()).p[1:size(Mf,1)]); verbose && println("unknowns ", cols, " singular values ", round.(svdvals(Mf), sigdigits=2)); end
        d = -(M[:,cols]\r); m = Float64(maximum(abs.(d)./w[cols])); a = min(1., .2/m); verbose && println("  residual ", Float64(maximum(abs.(r))), " step ", m); z[cols] += a*d; m < 10.0^(-dig) && return z, true; isfinite(m) || return z, false
    end
    z, false
end
if abspath(PROGRAM_FILE) == @__FILE__
    fn, ln, out = ARGS[1], parse(Int, ARGS[2]), ARGS[3]; dig = length(ARGS) > 3 ? parse(Int, ARGS[4]) : 110; setprecision(BigFloat, ceil(Int, 3.33*(dig+90))); z = parse.(Float64, split(readlines(fn)[ln])); nv = length(z)-6
    z, ok = refine(z, nv, dig+15); ok || error("no convergence"); A, b, c, d = joinall(z[1:nv], z[nv+1:end], big(1)/3); n = length(b); println("consistency ", d.resL, " ", d.resR, " mixings ", Float64.(d.thL), " zeta n^2 ", d.zn, " row sums ", Float64(maximum(abs.(vec(sum(A, dims=2))-c))))
    println("c ", round.(Float64.(c), digits=5)); println("b ", round.(Float64.(b), sigdigits=4)); println("max a ", Float64(maximum(abs.(A))), " moments ", Float64(maximum(abs(sum(b.*c.^k)-big(1)/(k+1)) for k in 0:15)))
    for i in (2,3,4,5,6,7,8,10,11); abs(b[i]) < big(10.)^(-dig) || error("weight $i"); b[i] = 0; end
    isfile(out) && error("exists"); fm(x) = Printf.format(Printf.Format("%.$(dig)e"), x)
    open(out, "w") do io
        println(io, "# explicit Runge-Kutta method, $n stages, order 16 (all rooted trees), numerical, $dig digits")
        println(io, n == 32 ? "# x xi z1 W1 w3 w4 t4 c D w' w'' X ka | r2 r3 x6 x8 x10 th = " : "# x xi z1 W1 w3 c D w' w'' | r2 r3 x6 x8 x10 th = ", join(fm.(z), " "))
        for i in 1:n, j in 1:i-1; println(io, "a $i $j ", fm(A[i,j])); end; for i in 1:n; println(io, "b $i ", fm(b[i])); end
    end
end
