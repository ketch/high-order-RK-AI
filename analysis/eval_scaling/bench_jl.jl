# Single-threaded timing and peak memory of the Julia triangular kernel (search/reduced_ns/trijac_kernel.jl,
# via search/structured_ns/structured_ns.jl, both included read-only).
# Usage: julia -t 1 --project=ENV bench_jl.jl s p METHOD [secs]
# METHOD: jl_res (resonly!), jl_rj (kernel!: r + J), jl_jtr (kernel! then J'r), jl_jtj (J'J by BLAS syrk)
using LinearAlgebra, Printf, JSON, Random
BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "..", "..", "search", "structured_ns", "structured_ns.jl"))
include(joinpath(@__DIR__, "trijac_slots.jl"))
s, p, meth = parse(Int, ARGS[1]), parse(Int, ARGS[2]), ARGS[3]
secs = length(ARGS) > 3 ? parse(Float64, ARGS[4]) : 3.0
base = Sys.maxrss() / 2^20
t0 = time()
K = Kernel(joinpath(@__DIR__, "data", "table_s$(s)_p$(p).json"), s)
n = s * (s - 1) ÷ 2 + s
x = 0.4 .* sin.(1.0 .+ (0:n-1))          # same point as bench_py.py
fn = if meth == "jl_res"
    y -> resonly!(K, y)
elseif meth == "jl_rj"
    y -> kernel!(K, y)
elseif meth == "jl_slots"
    SK = SlotKernel(K)
    kernel!(K, x); r0 = copy(K.r); J0 = copy(K.J)          # reference: the existing kernel
    kernel_slots!(SK, x)
    err = max(maximum(abs, K.r .- r0) / maximum(abs, r0), maximum(abs, K.J .- J0) / maximum(abs, J0))
    @assert err < 1e-12 "slot kernel disagrees with kernel!: $err"
    println(stderr, "jl_slots: rel err vs kernel! = $err, slots $(SK.nslots) of $(size(K.P, 2))")
    y -> kernel_slots!(SK, y)
elseif meth == "jl_rev"
    RK = RevKernel(K)
    kernel!(K, x); r0 = copy(K.r); J0 = copy(K.J)
    kernel_rev!(RK, x)
    err = max(maximum(abs, K.r .- r0) / maximum(abs, r0), maximum(abs, K.J .- J0) / maximum(abs, J0))
    @assert err < 1e-12 "reverse kernel disagrees with kernel!: $err"
    println(stderr, "jl_rev: rel err vs kernel! = $err")
    y -> kernel_rev!(RK, y)
elseif meth == "jl_jtr"
    g = zeros(n); y -> (kernel!(K, y); mul!(g, K.J', K.r))
elseif meth == "jl_jtj"
    kernel!(K, x); Jc = copy(K.J); H = zeros(n, n); y -> BLAS.syrk!('U', 'T', 1.0, Jc, 0.0, H)
else
    error("unknown method")
end
fn(x); fn(x)
setup = time() - t0
chk = Dict{String,Float64}()
if meth in ("jl_slots", "jl_rev")
    chk["sumJ"] = sum(K.J); chk["sumJ2"] = sum(abs2, K.J)
elseif meth == "jl_rj"
    kernel!(K, x); chk["sumJ"] = sum(K.J); chk["sumJ2"] = sum(abs2, K.J)
elseif meth == "jl_res"
    resonly!(K, x); chk["sumr"] = sum(K.r); chk["sumr2"] = sum(abs2, K.r)
end
cnt = 0; t1 = time()
while true
    fn(x); global cnt += 1
    el = time() - t1
    (el >= secs && cnt >= 3 || cnt >= 100000) && break
end
el = time() - t1
println(JSON.json(Dict("s" => s, "p" => p, "method" => meth, "setup_s" => round(setup, digits=2),
    "ms" => el / cnt * 1e3, "calls" => cnt, "peak_rss_mb" => round(Sys.maxrss() / 2^20, digits=1),
    "base_rss_mb" => round(base, digits=1), chk...)))
