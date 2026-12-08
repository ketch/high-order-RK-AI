# RED=redq|redr2|reds FORM=fit julia wco.jl file.jsonl WORD op K marks [level j, or 0 for files of zeros] [max number]: coefficients of W_k in terms of psi_i J, psi_i, nodes, relations on the last elements E_3 > E_2 > E_1 of U(e-1)
include(get(ENV, "RED", "redq")*".jl"); include("dd.jl"); setprecision(300)
wd = ARGS[2]; op = parse(Int, ARGS[3]); K = parse(Int, ARGS[4]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[5]) if startswith(l, "$K ")][1]; lev = parse(Int, ARGS[6]); mx = parse(Int, ARGS[7]); P = RK(Float64, op, wd, K, mk); Q = RK(BigFloat, op, wd, K, BigFloat.(mk)); G = groups(P); GI = groups(P; ind=true); r3(x) = round.(Float64.(x), sigdigits=4); cnt = 0
D2 = RK(DD, op, wd, K, DD.(mk))
for l in readlines(ARGS[1])
    global cnt; lev > 0 && !occursin("\"j\":$lev,", l) && continue; m = match(r"\"v\":\[([^\]]*)\]", l); v = parse.(Float64, split(m[1], ",")); cnt += 1; cnt > mx && break
    n = lev == 0 ? G[end] : G[lev]; v, r = lmd(QF(P, n), ddres(z -> eqs(D2, z)[1:n]), v; it=30, tol=1e-15); D = eqs(Q, BigFloat.(v); detail=true); c = Q.p.c; d = Q.e+1; TM = c.TM[1:d, 1:d]; JM = c.JM[1:d, 1:d]; raw = D.raw; N = c.N+1
    ps(k) = raw[k+1]; full(x) = [x; zeros(BigFloat, N-length(x))]; pf(k) = (f -> dot(raw[k+1], full(f))); pJ(k) = (f -> dot(raw[k+1], c.JM*full(f))); L = [a for a in D.L if a[1] == :single && a[2] == Q.e]; kk = length(L)+1
    println("--- point $cnt residual ", r3(r), " all ", r3(norm(D.r)), " x ", r3(D.x), " d ", r3(D.d), " sizes ", r3(D.sizes))
    for (i, w) in enumerate(L); k = kk-i+1; B = reduce(hcat, [[(c.JM'*raw[j+1])[1:d] for j in k:-1:1]; [raw[j+1][1:d] for j in k-1:-1:0]]); a = (B'*B) \ (B'*w[3]); println("   W_$k node ", r3(w[4]), " coefficients psi_k J..psi_1 J ", r3(a[1:k] ./ a[1]), " psi_(k-1)..psi_0 ", r3(a[k+1:end] ./ a[1]), " error ", r3(norm(B*a .- w[3])/norm(w[3]))); end
    E2 = D.S2; f1 = D.f1; k1 = [pJ(1)(E2[:, 1]), pJ(1)(E2[:, 2])]; f2 = E2*k1 ./ norm(k1); f1 = f1 ./ norm(f1); sn = norm(raw[2]); T(f) = TM*f; J1(f) = JM*f
    val1(f) = [pf(0)(f)/norm(raw[1]), pf(1)(f)/sn, pf(2)(f)/norm(raw[3]), pJ(1)(f)/sn, pJ(2)(f)/norm(raw[3]), pf(1)(c.JM*c.JM*full(f))/sn, pf(0)(c.JM*full(f))/norm(raw[1])]
    println("   on f1: psi0 psi1 psi2 psi1J psi2J psi1JJ psi0J ", r3(val1(f1)), "\n   on f2: ", r3(val1(f2)), " y0 ", r3(pf(0)(T(f1))/pf(0)(f1)), " y1 ", r3(pJ(1)(T(f2))/pJ(1)(f2)))
end
