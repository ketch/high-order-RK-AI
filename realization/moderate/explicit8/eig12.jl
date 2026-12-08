# julia eig12.jl K marksfile e: at every change of level H-1 -> H in the sequence of redh.jl, before the last stage of order H-1 (dim U(H-2) = 2): the nodes y for which a stage of order H exists at once, i.e. n in A, n((s-y) .) = 0 on R = S/JF
# (eigenvalues of a square pencil if dim A = dim R), compared with the visible earlier nodes. 300 bits
include("redh.jl"); setprecision(300); K, e = parse(Int, ARGS[1]), parse(Int, ARGS[3]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[2]) if startswith(l, "$K ")][1]
for op in (5, 2), sd in 1:2
    P = RG(BigFloat, op, e, K, BigFloat.(mk)); v = BigFloat.(start(RG(Float64, op, e, K, mk), MersenneTwister(sd))); D = eqs(P, v; detail=true); c = P.p.c; n = e+1; TM = c.TM[1:n, 1:n]; JM = c.JM[1:n, 1:n]; e0 = basis(big(0.0), c.N, BigFloat)[1:n]; v0, p, m = opdata(BigFloat, op); w = sqrt(p^2/4-m)
    println("opening $op seed $sd: p, w ", Float64.((p/2+w, p/2-w)), " free nodes ", Float64.([l[4] for l in D.L if l[1] == :single && l[2] < e]))
    for (i, l) in enumerate(D.L); l[1] == :single && continue; H = l[2]; F = l[5]; H == 10 && continue
        # U(H-1) before the last stage of order H-1: killed by the rows of order >= H-1, i.e. by n, zn of the previous triple and the single stages since then
        pr = D.L[findlast(j -> D.L[j][1] == :triple && j < i, eachindex(D.L))]; Z = hcat(pr[3], pr[4], [g[3] for g in D.L[1:i-1] if g[1] == :single && g[2] == H-1]...); N(j, X) = (B = zeros(BigFloat, n, j-size(X, 2)); B[1:j+1, :] = cpl(hcat(e0[1:j+1], X[1:j+1, :]), nothing, j-size(X, 2)); B)
        S = N(H-1, Z); Q = gs(S'*(JM*F)); R = S*cpl(Q, nothing, size(S, 2)-2); A = N(H, JM*S); M0 = A'*R; M1 = A'*(TM*R); a, r = size(M0); print("  level $(H-1) -> $H: dim F $(size(F, 2)) S $(size(S, 2)) A $a R $r, least singular value of A on R ", @sprintf("%.1e", minimum(svdvals(Float64.(M0)))), "; check F in S ", @sprintf("%.0e", Float64(norm(F'*Z))))
        if a == r; ev = eigvals(Float64.(M1/M0)); println("; nodes ", ev); else; println("; not square"); end
    end
end
