# tab35.jl: tableau with 35 stages for given v[1:13] (z35.jl) and hidden parameters h[1:8] = r2, r3, x6, x8, x10, th, w', w''.  Left half: half91.jl and four stages of order 8; right half and join as in build12.jl
module HL; include("half91.jl"); end
include("z35.jl"); const NR = 17; const NL = 18
mixm(T, n, i, j, th) = (S = Matrix{T}(I, n, n); S[j,i] = th; S[j,j] = 1-th; Si = Matrix{T}(I, n, n); Si[j,i] = -th/(1-th); Si[j,j] = 1/(1-th); (S, Si))
function leftA(v::Vector{T}, de; al2=T(1)/3, verb=true) where T
    nod, P, t, rs = left35(v, de); H, r91, = HL.lefthalf91(v[1:5], al2); sd = v[1]/v[2]; x = nod/sd; jo = Float64[]; H.res = 0
    for i in 5:8; HL.add!(H, 8, x[i], HL.Ev(x[i])-sum(P[l,i]*HL.Ev(x[l]) for l in 1:4), true); push!(jo, HL.JORD[]); end; verb && println("left half: consistency ", maximum(r91), " ", H.res, " entries at equal nodes ", jo)
    A = zeros(T, NL, NL); for i in 1:NL, j in 1:i-1; A[i,j] = H.A[i][j]; end; n = A[:,2]; n[2] = 0; zs = [i for i in eachindex(H.ord) if H.ord[i] == 6][2:3]; rows = [pad(H.rows[z], NL) for z in zs]; n = n/maximum(abs.(n))
    M = T[r[k]*(k == 5 ? n[4]^2 : (n[6]-n[7])^2) for r in rows, k in (5, 7)]; s = M\T[sum(r.*n.*n) for r in rows]; verb && println("mixings of (4,5), (6,7): ", Float64.(s)); for (i, j, th) in ((4,5,s[1]), (6,7,s[2])); S, Si = mixm(T, NL, i, j, th); A = S*A*Si; end; for i in 1:NL, j in i:NL; A[i,j] = 0; end; sd*A, sd*H.c, nod, P
end
function rightA(v::Vector{T}, nod, P, h; verb=true) where T
    c, D, X = v[11:13]; m = midL(nz.(Tpol(nod, P)), c, D); m === nothing && throw(DomainError(0)); H = right31(T[zeros(T, 6); c; D; X], h, (nothing, m...), true); A = zeros(T, NR, NR); for i in 1:NR, j in 1:i-1; A[i,j] = c*H.A[i][j]; end; R = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; W = reduce(vcat, [permutedims(pad(H.rows[r], NR)) for r in R]); S, Si = mixm(T, NR, 4, 5, h[6]); A = S*A*Si; W = W*Si; for i in 1:NR, j in i:NR; A[i,j] = 0; end
    k = length(R); verb && println("right half: consistency ", H.res, ", rows of order >= 7: ", k); F = gsolve(T[H.fun[r][l+1]*c^l for r in R, l in 0:k-1], W); A, F, T[1-c*x for x in H.c]
end
function tableau(v::Vector{T}, de, h; verb=true) where T
    A1, c1, nod, P = leftA(v, de, verb=verb); RA, F, y = rightA(v, nod, P, h, verb=verb); F = F[:,NR:-1:1]; y = y[NR:-1:1]; A2 = T[RA[NR+1-j,NR+1-i] for i in 1:NR, j in 1:NR]; lv = [1; 9; 12:18]; nd = c1[lv]; B = BE(T); m = T[sum(F[l,i]*B[l,k] for l in axes(F, 1)) for i in 1:NR, k in 1:10]; V = T[x^k for k in 0:8, x in nd]; N = NL+NR
    X = gsolve(V, T[m[i,k+1]-y[i]*m[i,k] for k in 1:9, i in 1:NR]); rho = zeros(T, NR, NL); for i in 1:NR, a in 1:9; rho[i,lv[a]] = X[a,i]/(nd[a]-y[i]); end
    Y = gsolve(V, T[m[i,k+1]/k-sum((A2[i,j]*m[j,k] for j in 1:i-1), init=zero(T)) for k in 1:9, i in 1:NR]); la = zeros(T, NR, NL); la[:,lv] = permutedims(Y); a21 = la+A2*rho-rho*A1; b0 = gsolve(V, reshape(T[one(T)/k-sum(m[:,k]) for k in 1:9], 9, 1))[:,1]; b1 = vec(sum(rho, dims=1)); b1[lv] += b0; eta = T[ones(T, NL); [m[i,1]-sum(rho[i,:]) for i in 1:NR]]
    A = [A1 zeros(T, NL, NR); a21 A2]; T[A[i,j]*eta[j]/eta[i] for i in 1:N, j in 1:N], [b1; ones(T, NR)].*eta, [c1; y], nod, P
end
