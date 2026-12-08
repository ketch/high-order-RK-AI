# julia trk.jl WORD q K marks: ranks of A on R = S/JF before every block T and before the top triple, in 300 bits; A contains f'(0), f'(1)? space of n in A with n(s .) in A on R
include("reds.jl"); include("dd.jl"); setprecision(300)
wd = ARGS[1]; op = parse(Int, ARGS[2]); K = parse(Int, ARGS[3]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")][1]; Q = RK(BigFloat, op, wd, K, BigFloat.(mk)); rng = MersenneTwister(4)
const n = Q.e+1; const JM = Q.p.c.JM[1:n, 1:n]; const TM = Q.p.c.TM[1:n, 1:n]
"rank profile in 300 bits: pivots of a Gram-Schmidt process with column pivoting"
function piv(M0); M = BigFloat.(copy(M0)); p = Float64[]; for _ in 1:min(size(M)...); c = [norm(M[:, j]) for j in axes(M, 2)]; j = argmax(c); push!(p, Float64(c[j])); c[j] < big(10.0)^-80 && break; u = M[:, j] ./ c[j]; M = M .- u*(u'*M); end; round.(p, sigdigits=2); end
function chk(H, F, S7)
    JF = gs(JM*F); R = S7*cpl(S7'*JF, nothing, size(S7, 2)-2); A = annlo(BigFloat, Q.SR, n, nothing, H, JM*S7); println("H $H: dim F, S, A, R ", size(F, 2), " ", size(S7, 2), " ", size(A, 2), " ", size(R, 2), "; pivots of A on R ", piv(A'*R), "; of S + JS ", piv(hcat(S7, JM*S7)))
    h = big(10.0)^-40; N = Q.p.c.N; der(x) = ((basis(x+h, N, BigFloat) .- basis(x-h, N, BigFloat)) ./ 2h)[1:n]; B = annlo(BigFloat, Q.SR, n, nothing, H, zeros(BigFloat, n, 0)); for x in (big(0.0), big(1.0)); d = B*(B'*der(x)); println("   f'($(Float64(x))): part outside of A ", Float64(norm(d-A*(A'*d))/norm(d)), "; as a functional on R: f'(x)(s .) - x f'(x) ", Float64(norm(R'*(TM'*d) .- x .* (R'*d))/norm(R'*d))); end
    M0 = A'*R; M1 = A'*(TM*R); r = count(>(1e-60), piv(M0)); println("   rank of [M0; M1 combinations]: dim {n : n s in A on R} = ", size(A, 2)-(count(>(1e-30), piv(vcat(M0, M1)'))-r))
end
v = BigFloat.(start(Q, rng)); L = Any[]; Z = lower(Q, v[parts(Q)[2]]; L=L)
U0(j) = annlo(BigFloat, Q.SR, n, nothing, j, zeros(BigFloat, n, 0)); ls = [l for l in L if l[1] == :single]
iT = findfirst(l -> l[1] == :triple, L); G = L[1:(iT === nothing ? length(L) : iT-1)]; H = G[end][2]+1; cutk(X, g) = X*cpl(reshape(X'*g, :, 1), nothing, size(X, 2)-1); 
S7 = U0(H-1); for l in G; global S7; l[2] == H-1 && (S7 = cutk(S7, l[3])); end; F = U0(H-2); for l in G; global F; l[2] >= H-2 && size(F, 2) > 0 && (F = cutk(F, l[3])); end
chk(H, F, S7)
