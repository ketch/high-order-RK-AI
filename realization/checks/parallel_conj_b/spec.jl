# Part (1): exact GBS tableau, exact linear-order check, rank of the Jacobian modulo primes, and singular values of
# the Jacobian in high precision (BigFloat) in two parametrizations.
# Usage: julia --project=jlenv spec.jl CASE PREC OUTPREFIX [tie]
#   CASE = gbs12 (GBS(2,...,12) on widths 4,4,4,3,...,3, depth 12), gbs10 (GBS(2,...,10) on 3,3,3,3,3,3,3,2,2,
#   depth 10), k28 (the note's stored order-10 method, methods/s28_..., read from file K28FILE, widths 3^9)
#   PREC = BigFloat bits for the SVD.
using LinearAlgebra, GenericLinearAlgebra, Printf
include(joinpath(@__DIR__, "cat.jl"))
case = ARGS[1]; prec = parse(Int, ARGS[2]); outp = ARGS[3]; tie = length(ARGS) >= 4 ? Symbol(ARGS[4]) : :early
log = open(outp * ".log", "w")
say(x...) = (println(log, x...); flush(log); println(x...))

if case in ("gbs12", "gbs10")
    ns, widths, p = case == "gbs12" ? ([2, 4, 6, 8, 10, 12], [4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3], 12) :
                                      ([2, 4, 6, 8, 10], [3, 3, 3, 3, 3, 3, 3, 2, 2], 10)
    step, Aq, bq, extras = gbs_tableau(ns, widths; tie = tie, pad = false)
    s = length(bq)
    say("case $case: s = $s, widths $widths, steps $(step), extras $(extras), placement tie = $tie")
    t0 = time(); d = exact_defects(Aq, bq, p + 1)
    say("exact defects max|b w 1 - target| by word length 0..$p: ", join([string(Float64(v)) for v in d], " "),
        "  ($(round(time() - t0, digits = 1)) s)")
    @assert all(iszero, d[1:p]) && !iszero(d[p+1])
    say("=> linear order exactly $p [X]")
    free = schedule_free(step); P = Prob(p, s, free); zq = pack(P, Aq, bq)
    say("unknowns $(nunk(P)) (free a_ij $(length(free)) + b $s), conditions $(length(P.W))")
    # rank modulo two primes (abs mode; the row scaling of rel mode does not change the rank)
    for pr in (2305843009213693951, 2147483647)
        PRIME[] = pr
        t0 = time(); rz, Jz = resjac(P, Zp.(zq); mode = :abs)
        @assert all(iszero, rz)
        rk = rank_modp(Jz)
        say("rank of J modulo $pr: $rk  ($(round(time() - t0, digits = 1)) s)  [X: lower bound for the rank over Q]")
    end
    zT(T) = [cvt(T, v) for v in zq]
else
    p = 10; widths = fill(3, 9)
    setprecision(BigFloat, 512)
    A, b = read_method(ENV["K28FILE"], BigFloat); s = length(b)
    step = vcat(0, reduce(vcat, [fill(k, w) for (k, w) in enumerate(widths)]))
    for i in 1:s, j in 1:s
        A[i, j] != 0 && @assert step[j] < step[i] "stage $i depends on $j at step $(step[j]) >= $(step[i])"
    end
    free = schedule_free(step); P = Prob(p, s, free); zb = pack(P, A, b)
    say("case k28: s = $s, unknowns $(nunk(P)), conditions $(length(P.W)); stored values (61 digits)")
    zT(T) = T.(zb)
end

setprecision(BigFloat, prec)
for mode in (:rel, :abs)
    t0 = time(); r, J = resjac(P, zT(BigFloat); mode = mode)
    say("mode $mode: max|r| = ", Float64(maximum(abs, r)), "  J built in $(round(time() - t0, digits = 1)) s; row-norm range ",
        @sprintf("%.2e .. %.2e", Float64(minimum(norm.(eachrow(J)))), Float64(maximum(norm.(eachrow(J))))))
    t0 = time(); S = svdvals(J); say("  svd ($prec bits) $(round(time() - t0, digits = 1)) s")
    S = sort(S, rev = true)
    ls = [Float64(log10(max(x, big(10.0)^(-400)))) for x in S]; n = length(S); l1 = ls[1]
    open(outp * "_$(mode)_sv.txt", "w") do io
        foreach(v -> println(io, @sprintf("%.6f", v)), ls)
    end
    say("  n = $n, log10 S1 = $(round(l1, digits = 2)); log10(S_k/S1) every 10th: ",
        join([@sprintf("%.1f", ls[i] - l1) for i in 1:10:n], " "))
    gaps = sort([(ls[i] - ls[i+1], i) for i in 1:n-1], rev = true)
    say("  largest gaps (decades@index, log10(S_index/S1)): ",
        join([@sprintf("%.1f@%d(%.1f)", g, i, ls[i] - l1) for (g, i) in gaps[1:8]], " "))
    for thr in (8, 12, 14, 16, 20, 30, 40, 60)
        say("  #S > 1e-$thr S1: ", count(>(l1 - thr), ls))
    end
    # what float64 sees: the same Jacobian rounded to Float64 at the float64-rounded point
    r64, J64 = resjac(P, Float64.(zT(BigFloat)); mode = mode)
    S64 = svdvals(J64); l64 = log10.(max.(S64, 1e-300))
    say("  float64 J at the rounded point: log10(S_k/S1) every 10th: ", join([@sprintf("%.1f", l64[i] - l64[1]) for i in 1:10:n], " "))
    g64 = sort([(l64[i] - l64[i+1], i) for i in 1:n-1], rev = true)
    say("  float64 largest gaps: ", join([@sprintf("%.1f@%d(%.1f)", g, i, l64[i] - l64[1]) for (g, i) in g64[1:5]], " "))
end
say("done"); close(log)
