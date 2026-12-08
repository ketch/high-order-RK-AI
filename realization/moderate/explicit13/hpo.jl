# hpo.jl: hpr.jl of ../explicit10 for redo.jl (one element left in U(e-1); last letters q, u): x_1 is an eigenvalue, nodes of W_2, W_1, W_0.
# (hpl.jl of ../explicit8, for redq.jl with FORM=fit; RR must have the value of the search)
# julia hpk.jl in.jsonl line out.json FIRST.json [which last mark] [x_1]: zero of rsl.jl in high precision, nodes of the triples, list of the stages for build12.py
ENV["FORM"] = "fit"; ENV["TRI"] = "0"; include(get(ENV, "RED", "redo")*".jl"); include("dd.jl")
setprecision(430); const B = BigFloat; l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
op, e, K, I0 = num.(["op", "e", "K", "I"]); v0 = arr("v", Float64); mk = arr("mk", Float64); n = length(mk); wh = length(ARGS) > 4 ? parse(Int, ARGS[5]) : 0; m2 = [parse(B, strip(x, [' ', '"', '\n'])) for x in split(match(r"\"marks\":\[([^\]]*)\]", read(ARGS[4], String))[1], ",")]; m2 = [m2[1:n-1]; m2[n+wh]]; @assert maximum(abs, m2-mk) < 1e-6
wd = String(match(r"\"w\":\"([A-Za-z]*)\"", l)[1]); p = RK(Float64, op, wd, K, Float64.(m2)); P = RK(B, op, wd, K, m2); occursin("\"RR\":\"$RR\"", l) || error("RR"); q = RK(DD, op, wd, K, DD.(m2)); ng = groups(p)[end]; ni = groups(p; ind=true)[end]; v0, r0 = lmd(QF(q, ng), ddres(z -> eqs(q, z)), v0; it=30, tol=1e-15); w = max.(.2, abs.(v0)); println("double precision residual ", r0)
function chord(v)
    pin = nothing
    for it in 1:120
        (it-1) % 5 == 0 && it < 20 && (M = jaco(QF(P, ng), Float64.(v))*Diagonal(w); s = svdvals(M); k = ni; pin = pinv(M; rtol=.5*s[k]/s[1]); @printf("unknowns %d equations %d independent %d, singular values %s\n", length(v), size(M, 1), k, join([@sprintf("%.0e", z) for z in s], " ")))
        r = eqs(P, v); m = maximum(abs, r); v = v .- m .* B.(w .* (pin*Float64.(r ./ m))); it % 4 == 1 && (@printf("it %d residual %.1e\n", it, Float64(m)); flush(stdout)); m < B(10)^-115 && return v
    end
    error("no convergence")
end
v = chord(B.(v0)); D = eqs(P, v; detail=true); c = P.p.c; O = P.p.O; Dd = e+1; TM = c.TM[1:Dd, 1:Dd]; JM = c.JM[1:Dd, 1:Dd]; co(L) = L[1:Dd, :]; STG = Tuple{Int,B,Vector{B}}[]; x1 = length(ARGS) > 5 ? parse(B, ARGS[6]) : B("0.37"); lowd(f, j) = [k <= j+1 ? f[k] : zero(B) for k in eachindex(f)]
"nodes (y_g, y, y') of a triple: zeros of z^3 - e1 z^2 + e2 z - e3 with (cubic n) = 0 on F, all real and as far as possible from the nodes in av; n, nz: the functionals n, zn"
function nodes(n, nz, F, av)
    s = TM*F; s2 = TM*s; m = hcat(s2'*nz, s2'*n, s'*n, F'*n); M = hcat(-m[:, 2], m[:, 3], -m[:, 4]); b = -m[:, 1]; println("   consistency n(s.) = zn on sF: ", Float64(norm(s'*nz-s2'*n)/norm(s'*nz))); e0 = M'*((M*M') \ b); k = [M[1, 2]*M[2, 3]-M[1, 3]*M[2, 2], M[1, 3]*M[2, 1]-M[1, 1]*M[2, 3], M[1, 1]*M[2, 2]-M[1, 2]*M[2, 1]]; k = k ./ norm(k); best = nothing
    for t in [tan(pi*(j-.5)/4000-pi/2) for j in 1:4000]
        q = Float64.(e0 .+ t .* k); R = eigvals([0 0 q[3]; 1 0 -q[2]; 0 1 q[1]]); maximum(abs.(imag.(R))) > 1e-9 && continue; R = sort(real.(R)); ds = minimum([[abs(R[i]-a) for i in 1:3 for a in av]; R[2]-R[1]; R[3]-R[2]]); ql = ds/max(1, maximum(abs, R)/1.5)^2; (best === nothing || ql > best[1]) && (best = (ql, t, R))
    end
    best === nothing && error("no real nodes"); q = e0 .+ B(best[2]) .* k; R = B.(best[3]); for j in 1:3, _ in 1:12; z = R[j]; R[j] -= (z^3-q[1]*z^2+q[2]*z-q[3])/(3z^2-2q[1]*z+q[2]); end; println("   nodes ", Float64.(R), " distance ", best[1]); R
end
fixed() = Float64[0; 1; D.x[2:end]; x1; [s[2] for s in STG]; [Float64(l[4]) for l in D.L if l[1] == :single]; Float64(D.y1); real.(enodes(P, D)); (1 .- [0; D.m]) ./ D.d]
"a triple whose last stages have order H; r: W' = zn - r n (any value different from y')"
function triple!(n, nz, F, H; r=nothing); yg, y, y1 = nodes(n, nz, F, fixed()); W = nz .- y1 .* n; g = TM'*W .- y .* W; push!(STG, (H-1, yg, lowd(g, H-1))); push!(STG, (H, y, lowd(W, H))); push!(STG, (H, y1, lowd(nz .- (r === nothing ? y1+1 : r) .* n, H))); end
# first triple: n1 in the annihilator <f, g> of S6 in U0(9), with n1(s.) in <f, g> on U0(8)
S9 = co(O.S9); S8 = co(O.S8); an = S9*compl(gs(S9'*D.S6), P.E[1:8, 1:2]); JF = co(c.JM*O.S7); R = S8*compl(gs(S8'*JF), P.E[1:5, 1:3]); M = hcat(R'*(TM'*an), -(R'*an)); F0 = compl(gs(collect(M')), P.E[1:4, 4:4])[:, 1]; n1 = an*F0[1:2]; n1z = an*F0[3:4]; println("first triple: ", Float64(norm(R'*(TM'*n1 .- n1z))))
# zn of the first triple acts on U0(9)
triple!(n1, n1z, co(O.S7), 9)
"stages of a block E: eigenvectors and eigenvalues (nodes) of the 3 x 3 matrix of multiplication by s"
function eig!(l)
    k = eigK(c, l); n = size(k, 1); id = Matrix{B}(LinearAlgebra.I, n, n); ev = eigvals(Float64.(k)); maximum(abs.(imag.(ev))) > 0 && error("complex nodes $ev")
    for z0 in sort(real.(ev)); z = B(z0); q = B.(randn(MersenneTwister(1), n)); for _ in 1:12; q = (k' .- z .* id) \ q; q = q ./ norm(q); z1 = dot(q, k'*q); abs(z1-z) < B(10)^-118 && (z = z1; break); z = z1; end; println("   special node ", Float64(z), " residual ", Float64(norm(k'*q .- z .* q))); push!(STG, (l[2], z, lowd(l[3]*q, l[2]))); end
end
for l in D.L; l[1] == :single ? push!(STG, (l[2], l[4], lowd(l[3], l[2]))) : l[1] == :eig ? eig!(l) : triple!(l[3], l[4], l[5], l[2]; r=l[1] == :top ? l[6] : nothing); end
# l = 1: f in G with psi_1(sf) = x psi_1(f), psi_1(s^2 f) = x psi_1(sf); x = x_1
p1 = D.raw[2][1:Dd]; aa = D.G'*p1; bb = D.G'*(TM'*p1); cc = D.G'*(TM'*(TM'*p1)); q2 = aa[1]*bb[2]-aa[2]*bb[1]; q1 = -(aa[1]*cc[2]-aa[2]*cc[1]); q0 = bb[1]*cc[2]-bb[2]*cc[1]      # det(b - x a, c - x b) = q2 x^2 + q1 x + q0
dis = q1^2-4q2*q0; dis < 0 && error("x_1 complex"); rts = [(-q1+sqrt(dis))/(2q2), (-q1-sqrt(dis))/(2q2)]; wr = length(ARGS) > 5 ? parse(Int, ARGS[6]) : 0; av = Float64[D.x[2:end]; [s[2] for s in STG]; (1 .- [0; D.m]) ./ D.d; 0; 1]; println("x_1: ", Float64.(rts)); x1 = wr > 0 ? rts[wr] : rts[argmax([minimum(abs.(Float64(r) .- av))/max(1, abs(Float64(r))) for r in rts])]
W0 = TM'*p1 .- x1 .* p1; h0 = D.G*(D.G'*W0); y0 = dot(W0, TM*h0)/dot(W0, h0); W1 = (c.JM'*D.raw[2])[1:Dd]; h1 = D.S2*(D.S2'*W1); W2 = D.W2[1:Dd]; h2 = D.U2*(D.U2'*W2); y2 = dot(W2, TM*h2)/dot(W2, h2); chk(W, y, U) = Float64(max(norm(U'*(JM'*W)), norm(U'*(TM'*W .- y .* W)))/norm(U'*W)); println("conditions of W_2, W_1, W_0: ", chk(W2, y2, D.U2), " ", chk(W1, D.y1, D.S2), " ", chk(W0, y0, D.G), " nodes ", Float64.([y2, D.y1, y0]))
push!(STG, (e, y2, W2)); push!(STG, (e, D.y1, W1)); push!(STG, (e, y0, W0))
xs = [x1; D.x[2:end]]; mom(nu, k) = (x = zeros(B, c.N+1); x[1] = sqrt(B(RR)); for _ in 1:k; x = c.TM*x; end; dot(nu, x[1:Dd])); str(z) = "\""*string(z)*"\""; nrmz(f) = f ./ norm(f)
open(ARGS[3], "w") do h
    println(h, "{\"op\":$op,\"e\":$e,\"K\":$K,\"I\":$I0,\"source\":\"$(basename(ARGS[1]))\",\"line\":$(ARGS[2]),\"d\":$(str(D.d)),\"marks\":[$(join(str.(D.m), ","))],\"x\":[$(join(str.(xs), ","))],")
    println(h, "\"stages\":[", join(["[$(f[1]),$(str(f[2])),[$(join([str(mom(nrmz(f[3]), k)) for k in 0:f[1]], ","))]]" for f in STG], ",\n"), "]}")
end
A = [xs; [s[2] for s in STG]]; println("orders ", [s[1] for s in STG], " nodes ", round.(Float64.([s[2] for s in STG]), digits=4), " least distance ", Float64(mindist([A; B(0); B(1)])))
