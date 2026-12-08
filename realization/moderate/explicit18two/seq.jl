# seq.jl: stage-by-stage computation of the left end in Float64 (nodes of the stages 9, 11, 12 as roots of pencils)
include("pol.jl")
onul(M; tol=1e-9) = (S = svd(M; full=true); r = count(>(tol*S.S[1]), S.S); S.V[:,r+1:end])
mat(vs, n) = reduce(hcat, [normalize(pad(v, n+1)[2:end]) for v in vs])          # columns: coefficients in V_n
"all pairs (x, nu): nu kills J U, (t-x)U, modulo the functionals known (columns of K)"
function pencil(U, n, K=zeros(n,0))
    N = nullspace(hcat(mat([Jp(f) for f in U], n), K)'); Um = reduce(hcat, [pad(f, n+1)[2:end] for f in U]); Ut = reduce(hcat, [pad(tm(f), n+1)[2:end] for f in U]); A = N'*Ut; B = N'*Um; m = size(A, 1); k = size(A, 2)
    out = Tuple{Float64,Vector{Float64}}[]; k >= m || error("free"); R = randn(k, m); E = eigen(A*R, B*R)
    for x in E.values; (isfinite(x) && abs(imag(x)) < 1e-8) || continue; y = real(x); S = svd((A-y*B)'; full=true); S.S[end] < 1e-9*S.S[1] && push!(out, (y, N*S.V[:,end])); end; sort(out, by=first)
end
tm(f::Vector{T}) where T = T[zero(T); f]
function openL(k, x8)
    o = 1.0; p3 = pmul([0,o], pmul([-o,o], [-o/2,o])); u4 = sh(p3, k); a = k^3*(6k^2-15k+10); n7 = Ev(k,7)-a*Ev(o,7); F = Jp(u4); n8 = Ev(x8,7)-ev(F,x8)/ev(F,o)*Ev(o,7); n7, n8, u4
end
if abspath(PROGRAM_FILE) == @__FILE__
    Random.seed!(parse(Int, ARGS[1])); R(x) = round.(x, digits=5)
    for _ in 1:8
        k, x8, x10, x13 = 2rand(4).-0.5; n7, n8, u4 = openL(k, x8); U = ker([n7, n8], 5); P9 = pencil(U, 6); println("k,x8,x10,x13 ", R([k,x8,x10,x13]), " x9: ", R(first.(P9)))
        for (x9, n9) in P9; abs(x9) < 1e-6 && continue; U = [f for f in ker([n7, n8, n9], 5)]; f1 = Jp(u4); C = hcat(mat([Jp(f) for f in U], 6), mat([sh(f, x10) for f in U], 6), n9); Z = nullspace(C'); println("  x9 ", R(x9), " nu9(Ju4) ", R(ap(n9, f1)), " dim of stage 10: ", size(Z, 2)); n10 = Z[:,1]
            U = ker([n9, n10], 6); P = pencil(U, 7); println("    x11: ", R(first.(P))); for (x11, n11) in P; abs(x11) < 1e-6 && continue; U = ker([n9, n10, n11], 6); Q = pencil(U, 7, reshape(n11, 7, 1)); println("      x11 ", R(x11), ": x12 ", R(first.(Q))); end
        end
    end
end
