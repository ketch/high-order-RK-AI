# prof_b.jl -- valuation v of the stage errors at the live stages (b_i != 0) of a stored method, and the
# numbers of new stage-error profiles at h^v, h^(v+1), h^(v+2), h^(v+3).
#   julia prof_b.jl FILE MODE KMAX [BITS=400] [SEED=1] [TAU=1e-30] [LIVETOL=1e-40]
# MODE = span (random elements of the spans, rkb.jl method (2)) or exact (all rooted trees through KMAX).
# "New at h^(v+j)": rank of span{E_(v+j)} modulo span{c^i E_(v+m) : m < j, i <= j-m} (c^i: entrywise powers
# of the nodes), E_k = stage errors of the trees of order k restricted to the live stages.
include(joinpath(@__DIR__, "rkb.jl"))

fn = ARGS[1]; mode = ARGS[2]; kmax = parse(Int, ARGS[3])
bits = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 400
seed = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 1
tau = length(ARGS) >= 6 ? parse(Float64, ARGS[6]) : 1e-30
livetol = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 1e-40      # live: |b_i| > livetol * max|b|
setprecision(BigFloat, bits); rng = MersenneTwister(seed)
t0 = time()
A, b = loadmethod(fn); n = size(A, 1); c = A * [BigFloat(1) for _ in 1:n]
bmax = maximum(abs, b); live = [i for i in 1:n if abs(b[i]) > BigFloat(livetol) * bmax]
small = [(i, Float64(b[i])) for i in 1:n if !iszero(b[i]) && abs(b[i]) <= BigFloat(livetol) * bmax]
L = length(live)
@printf("%s\n stages %d, live (|b_i| > %.0e max|b|) %d, nonzero but tiny weights: %s; mode %s, kmax %d, %d bits, seed %d, tau %.0e\n",
        fn, n, livetol, L, string(small), mode, kmax, bits, seed, tau)
println(" dead stages: ", [i for i in 1:n if !(i in live)])
R = L + 10

E = Vector{Matrix{BigFloat}}(undef, kmax)      # samples of the stage errors (live rows), L x R
S = Vector{Matrix{BigFloat}}(undef, kmax)      # samples of the stage values (live rows), scale reference
vall = fill(99, n)                              # valuations of single stages (exact mode only)
if mode == "span"
    V, W = spans(A, kmax; R=R, rng=rng)
    # order conditions on the forest samples: b.g = s/(m+1) for forests of order m (sanity check of the file)
    for m in 0:kmax-1
        Wm = W[m+1]; d = maximum(abs(sum(b .* Wm[1:n, s]) - Wm[n+1, s] / (m + 1)) for s in 1:size(Wm, 2))
        sc = maximum(abs(Wm[n+1, s]) for s in 1:size(Wm, 2))
        @printf("  order condition, trees of order %2d: max |b.g - 1/gamma| / scale = %.1e\n", m + 1, Float64(d / sc))
    end
    for k in 1:kmax
        Vk = V[k]; m = size(Vk, 2)
        Ek = Vk[1:n, :] .- (c .^ k) .* reshape(Vk[n+1, :], 1, m)
        E[k] = Ek[live, :]; S[k] = Vk[live, :]
    end
elseif mode == "exact"
    kids, ord, byord = gentrees(kmax)
    for k in 1:kmax
        @assert length(byord[k]) == A000081[k]
    end
    rows = sparserows(A); Phi = Vector{Vector{BigFloat}}(undef, length(kids)); gam = Vector{Int128}(undef, length(kids))
    for k in 1:kmax
        Ek = [BigFloat(0) for _ in 1:L, _ in 1:R]; Sk = [BigFloat(0) for _ in 1:L, _ in 1:R]
        ck = c .^ k
        for t in byord[k]
            g = [BigFloat(1) for _ in 1:n]; ga = Int128(k)
            for ch in kids[t]
                g .*= Phi[ch]; ga *= gam[ch]
            end
            Phi[t] = amul(rows, g); gam[t] = ga
            d = Phi[t] .- ck ./ ga
            for s in 1:n
                if vall[s] == 99 && abs(d[s]) > BigFloat(10)^(-40)
                    vall[s] = k
                end
            end
            r = randbig(rng, R)
            dl = d[live]; pl = Phi[t][live]
            for s in 1:R
                Ek[:, s] .+= r[s] .* dl; Sk[:, s] .+= r[s] .* pl
            end
        end
        E[k] = Ek; S[k] = Sk
    end
    println(" valuations of single stages (first order with |delta| > 1e-40; 99: none through kmax): ", vall)
else
    error("mode")
end
@printf(" setup %.0f s\n", time() - t0)

# ranks order by order
v = 0
for k in 1:kmax
    ref = spansv(S[k])[1]; sv = spansv(E[k]); r = rankof(sv, ref, tau)
    @printf("  order %2d: max|E| / max|stage values| = 10^%.1f, rank %d; log10 sv/ref: %s\n", k,
            lg(maximum(abs, E[k]) / maximum(abs, S[k])), r, fmtsv(sv[1:min(end, r + 10)], ref))
    if r > 0 && v == 0
        global v = k
    end
end
v == 0 && (println(" no nonzero stage error through order ", kmax); exit())
println(" v = ", v)
Cd = Diagonal(c[live])
newp = Int[]
for j in 0:kmax-v
    base = Matrix{BigFloat}(undef, L, 0)
    for m in 0:j-1, i in 0:j-m
        base = hcat(base, Cd^i * E[v+m])
    end
    ref = spansv(S[v+j])[1]
    r0 = size(base, 2) == 0 ? 0 : rankof(spansv(base), ref, tau)
    sv1 = spansv(hcat(base, E[v+j])); r1 = rankof(sv1, ref, tau)
    push!(newp, r1 - r0)
    @printf("  h^%d: rank of the base %d, with E_%d: %d, new %d; log10 sv/ref around the cut: %s\n", v + j, r0, v + j, r1, r1 - r0,
            fmtsv(sv1[max(1, r1 - 2):min(end, r1 + 8)], ref))
end
@printf(" RESULT %s: stages %d, live %d, v = %d, new profiles from h^v on: %s  (%.0f s)\n", basename(fn), n, L, v, join(newp, ", "), time() - t0)
