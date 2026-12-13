# Reading chart data (JSON term lists written by e2_json.py) and building shapes mod p.
using JSON
include("engine.jl")

struct Chart
    i::Int
    flag::String
    h::Vector{QP}
    q::Vector{QP}
    A::Vector{QP}
    B::Vector{QP}
    guard::Vector{QP}
    cond::Union{Nothing,QP}
end

function load_chart(dir, i, flag)
    d = JSON.parsefile(joinpath(dir, "chart$(i)_$(flag).json"))
    Chart(i, flag, [QP(x) for x in d["h"]], [QP(x) for x in d["q"]], [QP(x) for x in d["A"]], [QP(x) for x in d["B"]],
          [QP(x) for x in d["guard"]], d["cond"] === nothing ? nothing : QP(d["cond"]))
end

# shape h + lam q at (a0, b0)
shape_hq(ch::Chart, a0, b0, lam) = [evalQP(ch.h[j], a0, b0) + lam * evalQP(ch.q[j], a0, b0) for j in 1:5]

# shape from the flag pair k: f* = B_k h - A_k q (projectively h + lambda q with lambda = -A_k/B_k)
function shape_flag(ch::Chart, a0, b0, k)
    A = evalQP(ch.A[k], a0, b0); B = evalQP(ch.B[k], a0, b0)
    [B * evalQP(ch.h[j], a0, b0) - A * evalQP(ch.q[j], a0, b0) for j in 1:5]
end
