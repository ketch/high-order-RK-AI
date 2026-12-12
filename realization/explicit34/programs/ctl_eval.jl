# ctl_eval.jl (rk_explicit34): equations of RED (redoe/redo/redup) at the zeros of a file (positive control: known zeros of another program)
# julia ctl_eval.jl zeros.jsonl nlines
include(get(ENV, "RED", "redoe")*".jl"); include("dd.jl")
for (i, l) in enumerate(readlines(ARGS[1])); i > parse(Int, ARGS[2]) && break
    num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k) = parse.(Float64, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
    wd = String(match(r"\"w\":\"([A-Za-z]*)\"", l)[1]); v = arr("v"); mk = arr("mk"); K = num("K")
    P = RK(Float64, num("op"), wd, K, mk); Q = RK(DD, num("op"), wd, K, DD.(mk))
    n = length(start(P, MersenneTwister(1))); r = Float64.(eqs(Q, DD.(v)))
    println("line $i word $wd K $K unknowns file $(length(v)) program $n; equations $(length(r)); max residual ", maximum(abs, r), "; groups ", groups(P))
end
