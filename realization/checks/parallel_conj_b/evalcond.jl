# Rounding-error amplification of the relative caterpillar residuals: E_w = (|b|^T |X_1| ... |X_L| 1) / target_w
# (|C| = diag(|A| 1) is used, a slight overestimate). A float64 evaluation of r_w = (b w 1)/target_w - 1 has an error of
# order u * E_w (u = 1.1e-16, times a modest factor), so max_w u*E_w is the floor below which float64 residuals of the
# note's scaling cannot be trusted. Usage: julia evalcond.jl  (prints for the exact GBS points and given method files)
include(joinpath(@__DIR__, "cat.jl"))
function amp(A, b, p)
    s = length(b); Aa = abs.(Float64.(A)); ba = abs.(Float64.(b)); ca = Aa * ones(s)
    W = canon_words(p); best = (0.0, Int8[]); byL = zeros(p)
    for w in W
        v = ones(s)
        for k in length(w):-1:1
            v = w[k] == 1 ? Aa * v : ca .* v
        end
        e = dot(ba, v) / Float64(target(w))
        byL[length(w)+1] = max(byL[length(w)+1], e)
        e > best[1] && (best = (e, w))
    end
    best, byL
end
wstr(w) = join([x == 1 ? 'A' : 'C' for x in w])
for (lab, ns, widths, p) in (("GBS(2,...,10) exact", [2, 4, 6, 8, 10], [3, 3, 3, 3, 3, 3, 3, 2, 2], 10),
                              ("GBS(2,...,12) exact", [2, 4, 6, 8, 10, 12], [4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3], 12))
    step, Aq, bq, _ = gbs_tableau(ns, widths; pad = false)
    (e, w), byL = amp(Aq, bq, p)
    println(lab, ": max E_w = ", round(e, sigdigits = 3), " at w = ", wstr(w), "; u*max E_w = ", round(1.1e-16 * e, sigdigits = 2),
            "; max E_w by word length 0..$(p-1): ", join([string(round(x, sigdigits = 2)) for x in byL], " "))
end
for fn in ARGS
    setprecision(BigFloat, 256)
    A, b = read_method(fn, BigFloat); p = parse(Int, ENV["P"])
    (e, w), byL = amp(A, b, p)
    println(basename(fn), ": max E_w = ", round(e, sigdigits = 3), " at ", wstr(w), "; u*max = ", round(1.1e-16 * e, sigdigits = 2),
            "; by length: ", join([string(round(x, sigdigits = 2)) for x in byL], " "))
end
