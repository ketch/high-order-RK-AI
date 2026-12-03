# Measure cost of modeling the order conditions in JuMP's nonlinear interface (JuMP >= 1.15).
# Usage: julia jump_build.jl s p [solve_k]
using LinearAlgebra; BLAS.set_num_threads(1)
using JuMP, Ipopt
include("rkeval.jl")
s, p = parse(Int, ARGS[1]), parse(Int, ARGS[2])
T = loadtab(s, p); X = loadstarts(s, p)
function build(T; B = 20.0)
    s = T.s
    model = Model(Ipopt.Optimizer)
    set_silent(model)
    @variable(model, -B <= x[1:nvar(T)] <= B)
    A = Matrix{Any}(zeros(s, s)); q = 0
    for i in 1:s, j in 1:i-1; q += 1; A[i, j] = x[q]; end
    b = x[q+1:q+s]
    P = Matrix{Any}(undef, s, T.n); P[:, 1] .= 1.0
    for (eo, ei, so, sl, sr) in T.levels
        for (o, u) in zip(eo, ei)
            for i in 1:s
                P[i, o] = i == 1 ? 0.0 : sum(A[i, j] * P[j, u] for j in 1:i-1)
            end
        end
        for (o, l, rr) in zip(so, sl, sr), i in 1:s
            P[i, o] = P[i, l] * P[i, rr]
        end
    end
    r = [T.w[q] * sum(b[i] * P[i, t] for i in 1:s) - 1 for (q, t) in enumerate(T.sel)]
    @objective(model, Min, 0.5 * sum(ri^2 for ri in r))
    return model, x
end
# count nodes in the expanded expression tree of the objective
nodes(e::NonlinearExpr) = 1 + sum(nodes(a) for a in e.args; init = 0)
nodes(e::QuadExpr) = length(e.terms) + length(e.aff.terms) + 1
nodes(e::AffExpr) = length(e.terms) + 1
nodes(e) = 1
GC.gc()
t0 = time(); model, x = build(T); t1 = time()
println("($s,$p) build_s=$(round(t1-t0, digits=2)) objective_tree_nodes=$(nodes(objective_function(model)))")
set_optimizer_attribute(model, "max_iter", 0)
set_start_value.(x, clamp.(X[:, 1], -19.98, 19.98))
t0 = time(); optimize!(model); t1 = time()
println("($s,$p) first optimize! (max_iter=0, includes compilation) s=$(round(t1-t0, digits=2))")
t0 = time(); optimize!(model); t1 = time()
println("($s,$p) second optimize! (max_iter=0) s=$(round(t1-t0, digits=2))")
if length(ARGS) > 2
    set_optimizer_attribute(model, "max_iter", length(ARGS) > 3 ? parse(Int, ARGS[4]) : 3000); set_optimizer_attribute(model, "tol", 1e-16)
    set_optimizer_attribute(model, "acceptable_iter", 0)
    k = parse(Int, ARGS[3])
    set_start_value.(x, clamp.(X[:, k+1], -19.98, 19.98))
    t0 = time(); optimize!(model); t1 = time()
    xv = value.(x); r = residual(T, xv)
    println("jump_ipopt $s $p $k maxres=$(maximum(abs, r)) maxcoef=$(maximum(abs, xv)) iters=$(barrier_iterations(model)) s=$(round(t1-t0,digits=2)) $(raw_status(model))")
end
if length(ARGS) > 4   # timed repeat after warm-up
    for it in (parse(Int, ARGS[5]),)
        set_optimizer_attribute(model, "max_iter", it)
        set_start_value.(x, clamp.(X[:, 2], -19.98, 19.98))
        t0 = time(); optimize!(model); t1 = time()
        println("($s,$p) timed: $(barrier_iterations(model)) Ipopt iterations in $(round(t1-t0, digits=3)) s => $(round(1000*(t1-t0)/max(1,barrier_iterations(model)), digits=2)) ms/iter")
    end
end
