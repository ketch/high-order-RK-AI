# Control of the fiber check on ChatGPT's branch-3 deletion witnesses (sample_points.json, data only):
# at each witness shape the full one-end candidate set (Phi, all node minors, division) is computed.
# Witnesses that satisfy the node equations and the division (t1_samples.log) must appear as candidates.
include("common.jl")
const SCALE = Dict(0 => 2)   # json q = 2 * my q in chart 0
pts = JSON.parsefile(ARGS[1])
for key in sort(collect(keys(pts)))
    br, ch, flag = split(key, "/")
    br == "3" || continue
    p, av, bv, lv, cv, wv, full = pts[key]
    chart = load_chart(ARGS[2], parse(Int, ch), String(flag))
    K = GF(p)
    f = shape_hq(chart, K(av), K(bv), K(lv * get(SCALE, parse(Int, ch), 1)))
    res = fiber_check(f)
    found = false
    cl = res[1] == :candidates ? res[2] : (res[1] == :degenerate ? res[3] : [])
    if !isempty(cl)
        for (cs, kind, h) in cl
            if cs == string(K(cv)) && kind == "affine w" && iszero(evaluate(h, K(wv)))
                found = true
            end
        end
    end
    println(key, " p=", p, " c=", cv, " w=", wv, " node eqs hold: ", full, " -> ", res[1], " ",
            res[2:end], "  witness among candidates: ", found)
end
