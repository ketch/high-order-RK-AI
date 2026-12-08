# julia tsts.jl WORD q K marks: reds.jl: derivatives against difference quotients in 300 bits, rounding, times, conditions of the free stages in 300 bits
include("reds.jl"); include("dd.jl"); setprecision(300)
wd = ARGS[1]; op = parse(Int, ARGS[2]); K = parse(Int, ARGS[3]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")][1]; P = RK(Float64, op, wd, K, mk); Q = RK(BigFloat, op, wd, K, BigFloat.(mk)); D2 = RK(DD, op, wd, K, DD.(mk)); rng = MersenneTwister(3); v = start(P, rng); println("e $(P.e) m $(P.m) I $(P.p.I) unknowns ", length(v), " hom ", P.hom, " nodes ", P.ny, " groups ", groups(P), " independent ", groups(P; ind=true))
r = eqs(P, v); R = eqs(Q, BigFloat.(v)); println("equations ", length(r), " double - 300 bits ", Float64(maximum(abs, r .- R)), " double-double ", Float64(maximum(abs, BigFloat.(eqs(D2, DD.(v))) .- R)))
f = QF(P, length(r)); M = jaco(f, v); h = BigFloat(10)^-30; M2 = reduce(hcat, [Float64.((eqs(Q, BigFloat.(v) .+ [i == j ? h : 0 for i in eachindex(v)]) .- R) ./ h) for j in eachindex(v)]); println("derivatives ", maximum(abs, M .- M2)/maximum(abs, M2)); jaco(f, v); println("Jacobian ms ", 1e3*@elapsed(for _ in 1:20; jaco(f, v); end)/20, ", residual in double-double ms ", (eqs(D2, DD.(v)); 1e3*@elapsed(for _ in 1:20; eqs(D2, DD.(v)); end)/20))
D = eqs(Q, BigFloat.(v); detail=true); n = P.e+1; JM = Q.p.c.JM[1:n, 1:n]; TM = Q.p.c.TM[1:n, 1:n]; println("stages ", [(l[1], l[2]) for l in D.L])
# the spaces U(j) computed again from all functionals: U(j) = polynomials of degree <= j killed by the seed and by the stages of order >= j
function UU(j, k); Z = [Q.SR[j]]; for l in D.L[1:k]; F = l[1] == :single ? [(l[2], l[3])] : l[1] == :triple ? [(l[2]-1, TM'*l[4]), (l[2], l[3]), (l[2], l[4])] : []; for (H, g) in F; H >= j && push!(Z, reshape(g[1:j+1], :, 1)); end; end; X = reduce(hcat, Z); size(X, 2) >= j+1 && return zeros(BigFloat, n, 0); B = zeros(BigFloat, n, j+1-size(X, 2)); B[1:j+1, :] = cpl(X, nothing, j+1-size(X, 2)); B; end
"pivots of a Gram-Schmidt process with column pivoting"
function piv(M0); M = BigFloat.(copy(M0)); p = Float64[]; for _ in 1:min(size(M)...); c = [norm(M[:, j]) for j in axes(M, 2)]; j = argmax(c); push!(p, Float64(c[j])); c[j] < big(10.0)^-80 && break; u = M[:, j] ./ c[j]; M = M .- u*(u'*M); end; round.(p, sigdigits=2); end
Z0 = lower(Q, BigFloat.(v)[parts(Q)[2]]); println("top level: pivots of A on R ", piv(Z0.AR))
nrm2(x) = isempty(x) ? 0.0 : Float64(maximum(abs, x))
for (k, l) in enumerate(D.L)
    H = l[2]; if l[1] == :single; S = UU(H-1, k-1); g = l[3]; println("single ", H, ": dim U(H-2..H) ", [size(UU(j, k-1), 2) for j in H-2:H], " g J, g(s-y) on U(H-1): ", nrm2(g'*JM*S), " ", nrm2(g'*(TM*S .- l[4] .* S)), " g on it ", nrm2(g'*S))
    elseif l[1] == :triple; S = UU(H-1, k-1); F = UU(H-2, k-1); n1, nz = l[3], l[4]; println("triple ", H, ": dim U(H-2..H) ", [size(UU(j, k-1), 2) for j in H-2:H], " n J, zn J on S: ", nrm2(n1'*JM*S), " ", nrm2(nz'*JM*S), " zn - n s on S ", nrm2((n1'*TM .- nz')*S), "; singular values of n, zn, z^2 n on S ", svdvals(Float64.(hcat(S'*n1, S'*nz, S'*(TM'*nz)))), " angles of n with f'(0), f'(1): n, zn on S modulo them"); end
end
