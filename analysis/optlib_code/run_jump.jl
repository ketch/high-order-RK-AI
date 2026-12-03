# JuMP + Ipopt: min 1/2||r||^2 s.t. |x| <= B, exact Hessian (JuMP AD). Usage: julia run_jump.jl s p k0 k1 [B] [max_iter]
using LinearAlgebra; BLAS.set_num_threads(1)
using JuMP, Ipopt
include("rkeval.jl")
s, p, k0, k1 = parse.(Int, ARGS[1:4])
B = length(ARGS) > 4 ? parse(Float64, ARGS[5]) : 20.0
MI = length(ARGS) > 5 ? parse(Int, ARGS[6]) : 3000
T = loadtab(s, p); X = loadstarts(s, p)
model = Model(Ipopt.Optimizer); set_silent(model)
@variable(model, -B <= x[1:nvar(T)] <= B)
A = Matrix{Any}(zeros(s, s)); q = 0
for i in 1:s, j in 1:i-1; global q += 1; A[i, j] = x[q]; end
b = x[q+1:q+s]
P = Matrix{Any}(undef, s, T.n); P[:, 1] .= 1.0
for (eo, ei, so, sl, sr) in T.levels
    for (o, u) in zip(eo, ei), i in 1:s
        P[i, o] = i == 1 ? 0.0 : sum(A[i, j] * P[j, u] for j in 1:i-1)
    end
    for (o, l, rr) in zip(so, sl, sr), i in 1:s
        P[i, o] = P[i, l] * P[i, rr]
    end
end
r = [T.w[q] * sum(b[i] * P[i, t] for i in 1:s) - 1 for (q, t) in enumerate(T.sel)]
@objective(model, Min, 0.5 * sum(ri^2 for ri in r))
set_optimizer_attribute(model, "max_iter", MI); set_optimizer_attribute(model, "tol", 1e-16)
set_optimizer_attribute(model, "acceptable_iter", 0)
function run(k)
    set_start_value.(x, clamp.(X[:, k+1], -0.999B, 0.999B))
    t0 = time(); optimize!(model); dt = time() - t0
    xv = value.(x); rv = residual(T, xv); mx = maximum(abs, rv)
    println("jumpipopt $s $p $k $(Int(mx < 1e-10)) $(round(mx, sigdigits=4)) $(round(maximum(abs, xv), sigdigits=3)) $(barrier_iterations(model)) $(round(dt, digits=2)) $(replace(string(raw_status(model)), " " => "_"))")
    flush(stdout)
end
run(k0)
for k in k0:k1-1; run(k); end
