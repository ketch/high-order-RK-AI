# newton_check.jl (check B, order 34): Newton's method with the exact (ForwardDiff, BigFloat) Jacobian on the 20 equations of
# redup.jl (word TEPt, FORM = fit), started like hpr.jl. Purpose: test whether the zero is regular (Jacobian of full row rank) and
# whether the convergence is quadratic. hpr.jl itself uses a chord iteration with a double-precision Jacobian.
# Run in a scratch copy of the author's workstation folder (uses redup.jl, dd.jl):
#   RED=redup julia newton_check.jl data/B34a.zeros.jsonl LINE data/k17T1.json [BITS] [NIT]
ENV["FORM"] = "fit"; ENV["TRI"] = "0"; include(get(ENV, "RED", "redr")*".jl"); include("dd.jl")
setprecision(length(ARGS) > 3 ? parse(Int, ARGS[4]) : 1200); const B = BigFloat; const NIT = length(ARGS) > 4 ? parse(Int, ARGS[5]) : 7
l = readlines(ARGS[1])[parse(Int, ARGS[2])]; num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
op, e, K, I0 = num.(["op", "e", "K", "I"]); v0 = arr("v", Float64); mk = arr("mk", Float64); n = length(mk)
m2 = [parse(B, strip(x, [' ', '"', '\n'])) for x in split(match(r"\"marks\":\[([^\]]*)\]", read(ARGS[3], String))[1], ",")]; m2 = [m2[1:n-1]; m2[n]]; @assert maximum(abs, m2-mk) < 1e-6
wd = String(match(r"\"w\":\"([A-Za-z]*)\"", l)[1]); p = RK(Float64, op, wd, K, Float64.(m2)); P = RK(B, op, wd, K, m2); occursin("\"RR\":\"$RR\"", l) || error("RR")
q = RK(DD, op, wd, K, DD.(m2)); ng = groups(p)[end]; ni = groups(p; ind=true)[end]
v0, r0 = lmd(QF(q, ng), ddres(z -> eqs(q, z)), v0; it=30, tol=1e-15); w = B.(max.(.2, abs.(v0)))
println("word $wd, e $e, K $K, I $I0; unknowns $(length(v0)), equations $ng (independent by the author's count: $ni); double-double start residual $r0")
"the Jacobian of jaco (redup.jl) with BigFloat partials and a BigFloat point"
function jacoB(f::QF{T}, v::Vector{T}) where T
    q = f.q; on = one(T); ze = zero(T); ic, il, it = parts(q); nv0 = length(v); C0 = chain(q, v[ic]); nm = f.n-length(C0.r); Z0 = nm > 0 ? lower(q, v[il]) : nothing
    D = ForwardDiff.Dual{JTag,T,CH}; nc = length(C0.r); rest = copy(it); M = nothing
    g1 = [ic[i:min(end, i+CH-1)] for i in 1:CH:length(ic)]; g2 = [il[i:min(end, i+CH-1)] for i in 1:CH:length(il)]
    for (kind, gg) in ((1, g1), (2, g2)), g in gg
        s = copy(g); while length(s) < CH && !isempty(rest); push!(s, popfirst!(rest)); end
        wv = [D(x) for x in v]; for (k, i) in enumerate(s); wv[i] = D(v[i], ForwardDiff.Partials(ntuple(j -> j == k ? on : ze, CH))); end
        C = kind == 1 ? chain(q, wv[ic]) : C0; Z = kind == 2 && nm > 0 ? lower(q, wv[il]) : Z0; r = topst(q, C, Z, wv[it]; nmax=nm); M === nothing && (M = zeros(T, nc+length(r), nv0))
        for (k, i) in enumerate(s); if kind == 1; for j in 1:nc; M[j, i] = ForwardDiff.partials(C.r[j], k); end; end; for j in eachindex(r); M[nc+j, i] = ForwardDiff.partials(r[j], k); end; end
    end
    while !isempty(rest); s = splice!(rest, 1:min(CH, length(rest))); wv = [D(x) for x in v[it]]; for (k, i) in enumerate(s); wv[findfirst(==(i), it)] = D(v[i], ForwardDiff.Partials(ntuple(j -> j == k ? on : ze, CH))); end; r = topst(q, C0, Z0, wv; nmax=nm); for (k, i) in enumerate(s), j in eachindex(r); M[nc+j, i] = ForwardDiff.partials(r[j], k); end; end
    M[1:f.n, :]
end
v = B.(v0); f = QF(P, ng)
# control of jacoB: compare with central differences in two random directions
resB(z) = eqs(P, z; nmax=ng)[1:ng]
let M = jacoB(f, v), h = B(10)^-60
    for s in 1:2; d = B.(randn(MersenneTwister(s), length(v))); fd = (resB(v .+ h .* d) .- resB(v .- h .* d)) ./ (2h); @printf("control: |J d - central difference| / |J d| = %.1e\n", Float64(norm(M*d .- fd)/norm(M*d))); end
end
for it in 0:NIT
    r = resB(v); m = maximum(abs, r); @printf("Newton iteration %d: max residual %.2e", it, Float64(m))
    m < B(2)^(-precision(B)+40) && (println("  (precision floor)"); break)
    M = jacoB(f, v); Mw = M*Diagonal(w); s = svdvals(Float64.(Mw)); @printf("; scaled Jacobian %d x %d, singular values %.1e .. %.1e (smallest of %d)\n", size(Mw, 1), size(Mw, 2), s[1], s[end], length(s)); flush(stdout)
    global v = v .- w .* (Mw'*((Mw*Mw') \ r))       # minimum-norm Newton step (Gauss-Newton for a full-row-rank underdetermined system)
end
open(get(ENV, "OUTV", "/dev/null"), "w") do h; println(h, join(string.(v), " ")); end
