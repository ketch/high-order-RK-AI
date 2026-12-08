# build12.jl OPENFILE ZFILE LINE OUT DIGITS: tableau with 36 stages from a line "opening pr1 pr2 sg v[1:11] h[1:8]" of nl12.jl; refines the opening (7 equations), the join (9) and the three sums
const OPT = copy(ARGS); include("half17.jl"); include("nl12.jl")
const DIG = parse(Int, OPT[5]); setprecision(BigFloat, ceil(Int, 3.33*(DIG+130))); const NR = 17
function refine(f, x, tol; it=40); for k in 1:it; r = f(x); w = max.(big(.1), abs.(x)); M = ForwardDiff.jacobian(f, x).*w'; q = [sqrt(sum(abs2, M[i,:])) for i in eachindex(r)]; M = M./q; d = M'*(lu(M*M')\(r./q)); m = Float64(norm(d)); println("  step ", m); x -= w.*d; m < tol && return x; m > 10 && error("diverges"); end; error("no convergence"); end
"stage j := (1-th) stage j + th stage i (same node): A -> S A S^-1"
function mixm(T, n, i, j, th); S = Matrix{T}(I, n, n); S[j,i] = th; S[j,j] = 1-th; Si = Matrix{T}(I, n, n); Si[j,i] = -th/(1-th); Si[j,j] = 1/(1-th); S, Si; end
function left(z::Vector{T}, d, nod, P) where T
    H, rs, = open14(z); v, p, q = nsq(H); s = hcat(p, q)[1:2,:]\v[1:2]; println("opening: consistency ", maximum(rs), " third equation ", Float64(v[3]-p[3]*s[1]-q[3]*s[2])); x = nod/d; add!(H, 7, x[4], Ev(x[4]), true)
    for i in 5:8; add!(H, 8, x[i], Ev(x[i])-sum(P[l,i]*Ev(x[l]) for l in 1:4), true); println("  stage ", 11+i, " consistency ", H.res, " entry at an equal node ", JORD[]); end
    A = zeros(T, 19, 19); for i in 1:19, j in 1:i-1; A[i,j] = d*H.A[i][j]; end; for (i, j, th) in ((4,5,s[1]), (6,7,s[2])); S, Si = mixm(T, 19, i, j, th); A = S*A*Si; end; for i in 1:19, j in i:19; A[i,j] = 0; end; A, d*H.c
end
function right(wr, u::Vector{T}) where T
    c = u[17]; H = state(wr, u, true)[4]; A = zeros(T, NR, NR); for i in 1:NR, j in 1:i-1; A[i,j] = c*H.A[i][j]; end; R = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; W = reduce(vcat, [permutedims(pad(H.rows[r], NR)) for r in R]); S, Si = mixm(T, NR, 4, 5, u[25]); A = S*A*Si; W = W*Si; for i in 1:NR, j in i:NR; A[i,j] = 0; end
    k = length(R); println("right half: consistency ", H.res, ", rows of order >= 7: ", k); F = gsolve(T[H.fun[r][l+1]*c^l for r in R, l in 0:k-1], W); A, F, T[1-c*x for x in H.c]
end
function joined(z, u::Vector{T}, nod, P) where T
    A1, c1 = left(z, u[1], nod, P); RA, F, y = right(z[7:9], u); F = F[:,NR:-1:1]; y = y[NR:-1:1]; A2 = T[RA[NR+1-j,NR+1-i] for i in 1:NR, j in 1:NR]; lv = [1; 12:19]; nd = c1[lv]; B = BE(T); m = T[sum(F[l,i]*B[l,k] for l in axes(F, 1)) for i in 1:NR, k in 1:10]; V = T[x^k for k in 0:8, x in nd]; N = 19+NR
    X = gsolve(V, T[m[i,k+1]-y[i]*m[i,k] for k in 1:9, i in 1:NR]); rho = zeros(T, NR, 19); for i in 1:NR, a in 1:9; rho[i,lv[a]] = X[a,i]/(nd[a]-y[i]); end
    Y = gsolve(V, T[m[i,k+1]/k-sum((A2[i,j]*m[j,k] for j in 1:i-1), init=zero(T)) for k in 1:9, i in 1:NR]); la = zeros(T, NR, 19); la[:,lv] = permutedims(Y); a21 = la+A2*rho-rho*A1; b0 = gsolve(V, reshape(T[one(T)/k-sum(m[:,k]) for k in 1:9], 9, 1))[:,1]; b1 = vec(sum(rho, dims=1)); b1[lv] += b0; eta = T[ones(T, 19); [m[i,1]-sum(rho[i,:]) for i in 1:NR]]
    A = [A1 zeros(T, 19, NR); a21 A2]; T[A[i,j]*eta[j]/eta[i] for i in 1:N, j in 1:N], [b1; ones(T, NR)].*eta, [c1; y]
end
q = split(readlines(OPT[2])[parse(Int, OPT[3])]); k0, p1, p2, sg = parse.(Int, q[1:4]); pr = (p1, p2); lv2 = [a for a in 1:4 if !(a in pr)]; v = parse.(BigFloat, q[5:15]); h = parse.(BigFloat, q[16:23]); tol = big(10.)^(-DIG-40)
println("opening"); z = refine(eq7, parse.(BigFloat, split(readlines(OPT[1])[k0])), tol); wr = z[7:9]; println("join"); v = refine(v->join12(wr, v, pr, sg), v, tol); u19 = tou(wr, v, pr, sg); ix(a, b) = findfirst(==((a, b)), IQ); I3 = [ix(lv2[1], lv2[1]), ix(lv2[1], lv2[2]), ix(lv2[2], lv2[2])]
println("sums"); h = refine(h->trees17(wr, [eltype(h).(u19); h])[1][I3], h, tol); u = [u19; h]; println("all ten sums ", Float64.(trees17(wr, u)[1])); nod, P = live12(wr, v, pr, sg)
A, b, c = joined(z, u, nod, P); n = length(b); dead = [2:11; [11+i for i in pr]]; live = [i for i in 1:n if !(i in dead)]; println("stages ", n, " row sums ", Float64(maximum(abs.(vec(sum(A, dims=2))-c))), " max a ", Float64(maximum(abs.(A))), " weights on Z ", Float64(maximum(abs.(b[dead]))), " max b ", Float64(maximum(abs.(b))), " min b ", Float64(minimum(abs.(b[live])))); println("c ", round.(Float64.(c), digits=5)); println("b ", round.(Float64.(b), sigdigits=3))
b[dead] .= 0; out = OPT[4]; isfile(out) && error("exists"); fm(x) = Printf.format(Printf.Format("%.$(DIG)e"), x); open(out, "w") do io; println(io, "# explicit Runge-Kutta method, $n stages, order 17 (all rooted trees), numerical, $DIG digits"); println(io, "# left part of type (12,2), dead stages $(11+p1), $(11+p2), sign $sg; opening z = ", join(fm.(z), " ")); println(io, "# v = ", join(fm.(v), " ")); println(io, "# h = ", join(fm.(h), " ")); for i in 1:n, j in 1:i-1; println(io, "a $i $j ", fm(A[i,j])); end; for i in 1:n; println(io, "b $i ", fm(b[i])); end; end
