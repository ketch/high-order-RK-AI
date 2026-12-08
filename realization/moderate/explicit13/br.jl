# julia br.jl ZEROS.jsonl OUT.jsonl [steps]: for zeros of a word ending with p: k, l, node of the last free stage g, nodes of the first three top stages (redb.jl); with BR=2: l -> 0 inside the solution set, starting from each zero
include("redb.jl"); include("dd.jl"); BLAS.set_num_threads(1)
arr(l, k) = parse.(Float64, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ",")); num(l, k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1])
for (i, l) in enumerate(readlines(ARGS[1]))
    w = String(match(r"\"w\":\"([A-Za-z]*)\"", l)[1]); op, K = num(l, "op"), num(l, "K"); mk = arr(l, "mk"); v = arr(l, "v"); P = RK(Float64, op, w, K, mk); Q = RK(DD, op, w, K, DD.(mk)); g = groups(P)
    show1(v) = (D = eqs(Q, DD.(v); detail=true); r = Float64.(D.r); println("line $i residual $(norm(r)) groups $(norm.([r[(j == 1 ? 1 : g[j-1]+1):g[j]] for j in eachindex(g)])) k, l, node of g: ", Float64.(BRV[]), " nodes ", enodes(P, D), " sizes ", Float64.(D.sizes)); flush(stdout); r)
    r = show1(v); s = svdvals(jaco(QF(P, g[end]), v)*Diagonal(max.(.2, abs.(v)))); println("  singular values ", join([@sprintf("%.0e", x) for x in s], " "))
    BR == 2 || continue; ni = groups(P; ind=true)[end]; gl = g[1]; G = QF(P, g[end]); GD = ddres(z -> eqs(Q, z)); idx = 0      # position of l
    Pd = Float64.(BRV[][2]); for (j, x) in enumerate(r); abs(x-Pd) < 1e-12*abs(Pd) && (idx = j); end; println("  l is equation $idx, value $Pd"); st = .1; lo = r[idx]; println("start l = $lo")
    for it in 1:parse(Int, get(ARGS, 3, "300"))
        M = jaco(G, v); wt = max.(.2, abs.(v)); F = svd(M*Diagonal(wt)); tgt = zeros(length(r)); tgt[idx] = (1-st)*r[idx]; dl = F.V[:, 1:ni]*((F.U[:, 1:ni]'*(tgt .- r)) ./ F.S[1:ni]); mx = maximum(abs, dl); dl = dl .* min(1, .1/mx); z = v .+ wt .* dl; ok = true
        for c in 1:6; q = try GD(z) catch; ok = false; break; end; t2 = copy(q); t2[idx] = 0; norm(t2) < 1e-11 && break; c == 6 && (ok = false; break); M2 = jaco(G, z); F2 = svd(M2*Diagonal(wt)); h = -t2; h[idx] = 0; dz = F2.V[:, 1:ni]*((F2.U[:, 1:ni]'*h) ./ F2.S[1:ni]); maximum(abs, dz) > .1 && (ok = false; break); z = z .+ wt .* dz; end
        if ok; q = GD(z); ok = abs(q[idx]) < abs(r[idx]); end
        if ok; v = z; r = GD(v); st = min(1.0, 1.5st); else; st *= .4; end
        it % 20 == 0 && (@printf("  it %d l %.3e step %.1e size %.1f sv %.1e %.1e, |gradient of l in the solution set| %.1e\n", it, r[idx], st, maximum(abs, v), F.S[1], F.S[ni], F.S[ni]); flush(stdout)); (st < 1e-10 || norm(r) < 1e-12) && break
    end
    show1(v); open(ARGS[2], "a") do h; println(h, replace(l, r"\"v\":\[[^\]]*\]" => "\"v\":$v")); end
end
