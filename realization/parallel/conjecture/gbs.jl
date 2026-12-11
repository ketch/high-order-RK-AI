# Structured starts: Gragg-Bulirsch-Stoer (explicit midpoint, no smoothing step) extrapolation tableaux, laid out
# on a schedule (profile), with the free slots filled by "extra" stages.
#
# Sequence n (even): H = 1/n, y_1 = H K_1 (K_1 = f(y_0), stage 1), y_(k+1) = y_(k-1) + 2H f(y_k); chain stages
# Y_1..Y_(n-1) (stage Y_k evaluates f(y_k), its row of A is the coefficient vector of y_k); T_n = y_n. With r
# distinct even step numbers, T = sum_j gamma_j T_(n_j), gamma_j = prod_(i != j) x_i/(x_i - x_j), x = 1/n^2, has
# classical order 2r (HNW I, Section II.9; checks/literature_a/CHECK.md, Section 3) and the chains are independent.
using Random

# chain coefficient rows (exact): returns (rows, T) where rows[k] is a Dict stage-label => coefficient for y_k,
# labels: 0 = stage 1 (root), k = chain stage Y_k
function gbs_chain(n::Int)
    H = 1 // big(n)
    ys = Vector{Dict{Int,Rational{BigInt}}}(undef, n + 1)
    ys[1] = Dict{Int,Rational{BigInt}}()                 # y_0
    ys[2] = Dict(0 => H)                                 # y_1
    for k in 1:n-1                                       # y_(k+1) = y_(k-1) + 2H K_(Y_k)
        d = copy(ys[k]); d[k] = get(d, k, 0 // big(1)) + 2H
        ys[k+2] = d
    end
    [ys[k+1] for k in 1:n-1], ys[n+1]
end

function gbs_weights(ns::Vector{Int})
    x = [1 // big(n)^2 for n in ns]
    [prod(x[i] / (x[i] - x[j]) for i in eachindex(ns) if i != j; init = 1 // big(1)) for j in eachindex(ns)]
end

# Place chains (lengths n-1) on steps 1..d-1 with capacities `widths`, chain stages in increasing steps; the rest of
# the capacity is filled with extra stages. Returns (A, b, step) in Float64 with stages sorted by step (stage 1 first),
# or nothing if the random layout failed. `jitter` > 1 gives more varied layouts.
function gbs_start(ns::Vector{Int}, widths::Vector{Int}, rng; sig_extra = 0.1, jitter = 0.9, bextra = 0.0)
    d1 = length(widths)
    for attempt in 1:2000
        cap = copy(widths)
        place = Dict{Tuple{Int,Int},Int}()    # (sequence index, chain stage k) => step
        ok = true
        for jj in sortperm(ns, rev = true)
            L = ns[jj] - 1
            avail = [k for k in 1:d1 if cap[k] > 0]
            if length(avail) < L
                ok = false; break
            end
            score = [cap[k] + jitter * rand(rng) for k in avail]
            chosen = sort(avail[sortperm(score, rev = true)[1:L]])
            for (kk, st) in enumerate(chosen)
                place[(jj, kk)] = st; cap[st] -= 1
            end
        end
        ok || continue
        # stages: (step, label); label (jj, kk) for chain stages, (0, e) for extras
        stages = Tuple{Int,Tuple{Int,Int}}[(0, (0, 0))]
        for ((jj, kk), st) in place
            push!(stages, (st, (jj, kk)))
        end
        ne = 0
        for k in 1:d1, _ in 1:cap[k]
            ne += 1; push!(stages, (k, (-1, ne)))
        end
        sort!(stages, by = t -> (t[1], t[2]))
        s = length(stages); @assert s == 1 + sum(widths)
        idx = Dict(t[2] => i for (i, t) in enumerate(stages)); step = [t[1] for t in stages]
        A = zeros(s, s); b = zeros(s)
        gam = gbs_weights(ns)
        for (jj, n) in enumerate(ns)
            rows, T = gbs_chain(n)
            lab(l) = l == 0 ? 1 : idx[(jj, l)]
            for kk in 1:n-1
                i = idx[(jj, kk)]
                for (l, v) in rows[kk]
                    A[i, lab(l)] += Float64(v)
                end
            end
            for (l, v) in T
                b[lab(l)] += Float64(gam[jj] * v)
            end
        end
        for i in 1:s
            if stages[i][2][1] == -1
                for j in 1:i-1
                    step[j] < step[i] && (A[i, j] = sig_extra * randn(rng))
                end
                b[i] = bextra * randn(rng)
            end
        end
        return A, b, step
    end
    nothing
end
