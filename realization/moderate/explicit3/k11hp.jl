# QS=14 julia k11hp.jl in.jsonl line out.json: first parts of k10.jl without quadratic conditions (K = 11, seed of order 14), 430 bits
include("k10.jl")
setprecision(430); l = readlines(ARGS[1])[parse(Int, ARGS[2])]; v0 = parse.(Float64, split(match(r"\"v\":\[([^\]]*)\]", l)[1], ",")); br = match(r"\"br\":\"(.)\"", l)[1][1]; x4s = parse.(Float64, split(match(r"\"x4\":\[([^\]]*)\]", l)[1], ",")); K = parse(Int, match(r"\"K\":(\d+)", l)[1]); qs = parse(Int, ENV["QS"])
B = BigFloat; c = Ctx(B, K+3); U0 = seedU(c, qs, K); q = U0[K-2][1]; F(v) = eqs(c, q, br, K, v)
function newton(v)
    for it in 1:25
        r = F(v); M = ForwardDiff.jacobian(F, v); w = max.(B(1)/5, abs.(v)); A = M*Diagonal(w); d = -w .* (A'*((A*A') \ r)); v = v+d; @printf("it %d residual %.1e step %.1e\n", it, Float64(norm(r)), Float64(norm(d))); norm(d) < B(10)^-118 && return v
    end
    error("no convergence")
end
v = newton(B.(v0)); _, p, x, y, Ts, u = eqs(c, q, br, K, v; detail=true); L = U0[K+1]; for f in (Ts..., ev(c, x[1]), ev(c, x[2]), ev(c, x[3])); global L; length(L) > 1 && (L = cut(L, nrm(low(f, K)))); end
@assert length(L) == 1; Ju = J(c, L[1]); g(z) = dot(ev(c, z), Ju); X4 = map(x4s) do z; z = B(z); for _ in 1:12; h = B(10)^-40; z -= g(z)*2h/(g(z+h)-g(z-h)); end; z; end
mom(nu, k) = (e = zeros(B, c.N+1); e[1] = sqrt(B(12//10)); for _ in 1:k; e = c.TM*e; end; dot(nu, e))
Jq = J(c, q); b = tx(c, q, p[1]); BB = [b, Jq, J(c, Jq), J(c, b), c.TM*b]; o = one(B); z0 = zero(B); fs = Any[(K-2, p[1], dual([Jq, b, q], [z0, z0, o]))]
if br == 'A'; push!(fs, (K-1, p[2], dual(BB, [o, z0, z0, z0, p[2]])), (K-1, p[3], dual(BB, [z0, o, z0, p[3]-p[1], -p[4]])))
else; push!(fs, (K-1, p[1], dual(BB, [z0, o, z0, z0, z0])), (K-1, p[2], dual(BB, [o, z0, p[3], z0, p[2]]))); end
for i in 1:3; push!(fs, (K, y[i], low(Ts[i], K))); end; str(z) = "\""*string(z)*"\""
open(ARGS[3], "w") do h
    println(h, "{\"K\":$K,\"q\":$qs,\"br\":\"$br\",\"source\":\"$(basename(ARGS[1]))\",\"line\":$(ARGS[2]),\"marks\":[$(join(str.([x; X4]), ","))],"); println(h, "\"stages\":[", join(["[$(f[1]),$(str(f[2])),[$(join([str(mom(f[3], k)) for k in 0:f[1]], ","))]]" for f in fs], ",\n"), "]}")
end
println("marks ", Float64.([x; X4]), " nodes ", Float64.([f[2] for f in fs]))
