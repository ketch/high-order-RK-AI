# Compare Julia reverse kernels: allocations, type stability, timings, agreement with kernel!.
# Usage: julia -t 1 --project=ENV prof_rev.jl s p [secs]
using LinearAlgebra, JSON, Random, InteractiveUtils
BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "..", "..", "search", "structured_ns", "structured_ns.jl"))
include(joinpath(@__DIR__, "trijac_slots.jl"))
s, p = parse(Int, ARGS[1]), parse(Int, ARGS[2]); secs = length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 3.0
K = Kernel(joinpath(@__DIR__, "data", "table_s$(s)_p$(p).json"), s)
n = s * (s - 1) ÷ 2 + s
x = 0.4 .* sin.(1.0 .+ (0:n-1))
kernel!(K, x); r0 = copy(K.r); J0 = copy(K.J)
RK = RevKernel(K); RK2 = RevKernel2(K)
function tm(f, secs)
    f(); f(); c = 0; t0 = time_ns()
    while true
        f(); c += 1
        el = (time_ns() - t0) / 1e9
        (el >= secs && c >= 3) && return el / c * 1e3
    end
end
check(r, J) = max(maximum(abs, r .- r0) / maximum(abs, r0), maximum(abs, J .- J0) / maximum(abs, J0))
kernel_rev!(RK, x);   e1 = check(K.r, K.J)
kernel_rev2_J!(RK2, x); e2 = check(K.r, K.J)
kernel_rev2!(RK2, x); e3 = check(K.r, permutedims(RK2.JT))
kernel_rev3!(RK2, x); e4 = check(K.r, permutedims(RK2.JT))
@assert e4 < 1e-14 e4
@assert max(e1, e2, e3) < 1e-14 (e1, e2, e3)
a1 = @allocated kernel_rev!(RK, x); a2 = @allocated kernel_rev2!(RK2, x); a3 = @allocated kernel_rev2_J!(RK2, x)
# type stability of the inner function (any non-concrete type is printed in red / as ::Any)
io = IOBuffer()
code_warntype(io, resjac_rev2!, typeof.((K.r, RK2.JT, K.P, RK2.LAM, RK2.gA, RK2.At, x, s, K.kind, K.out, K.lft,
    K.rgt, K.sel, K.w, K.c0, RK2.ptr, RK2.nodes)))
unstable = occursin("::Any", String(take!(io)))
t_old = tm(() -> kernel_rev!(RK, x), secs)
t_new = tm(() -> kernel_rev2!(RK2, x), secs)
t_v3 = tm(() -> kernel_rev3!(RK2, x), secs)
t_newJ = tm(() -> kernel_rev2_J!(RK2, x), secs)
JTc = copy(RK2.JT); Jd = zeros(size(K.J)); t_tr = tm(() -> transpose!(Jd, JTc), secs)
println(JSON.json(Dict("s" => s, "p" => p, "err_rev" => e1, "err_rev2_J" => e2, "err_rev2_JT" => e3,
    "alloc_rev_bytes" => a1, "alloc_rev2_bytes" => a2, "alloc_rev2_J_bytes" => a3, "type_unstable_rev2" => unstable,
    "ms_rev" => t_old, "ms_rev2_JT" => t_new, "ms_rev2_J" => t_newJ, "ms_rev3_JT" => t_v3, "err_rev3" => e4, "ms_transpose" => t_tr)))
