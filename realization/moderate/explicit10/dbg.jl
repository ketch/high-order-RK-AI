include("redq.jl"); include("dd.jl")
for (i, l) in enumerate(readlines(ARGS[1])[1:4])
    num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ",")); wd = "t"; mk = arr("mk", Float64); v = DD.(arr("v", Float64)); Q = RK(DD, num("op"), wd, num("K"), DD.(mk)); q = Q; c = q.p.c; e = q.e; D = e+1; TM, JM = mats(c, D)
    ic, il, it = parts(q); C = chain(q, v[ic]); Z = lower(q, v[il]); L = Any[]; X = topst(q, C, Z, v[it]; L=L); n = L[1]; U = hcat(Z.JFb, kr(Z.R, hcat(n[3], n[4], TM'*n[4]), q.E)); println("$i FORM $FORM r ", round.(Float64.(X.r), sigdigits=2)); ys = v[it][end-1:end]; k = 3; y = ys[1]
    println("  nodes of v: ", Float64.(v[it]), " names ", names(q)[it]); U = DD.(U); A = C.Q[:, 1:6]; M = hcat(JM*U, TM*U .- y .* U); s = svdvals(Float64.(tmu(M, A))); println("  W_3: singular values of T(3) on J U, (s-y)U ", s); Y = kr(A, JM*U, q.E); println("  X ", size(Y), " kills JU: ", Float64(nv(tmu(Y, JM*U))), " pencil ", svdvals(Float64.(tmu(Y, TM*U .- y .* U))), " U orthonormal ", Float64(nv(tmu(U, U)-LinearAlgebra.I)), " |X U| ", svdvals(Float64.(tmu(Y, U))), " JU ", svdvals(Float64.(JM*U)))
end
