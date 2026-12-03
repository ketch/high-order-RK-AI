# Is the inner reverse loop of resjac_rev2! vectorized? Prints counts of vector types in the LLVM IR.
using LinearAlgebra, JSON, InteractiveUtils
include(joinpath(@__DIR__, "..", "..", "search", "structured_ns", "structured_ns.jl"))
include(joinpath(@__DIR__, "trijac_slots.jl"))
s, p = 18, 11
K = Kernel(joinpath(@__DIR__, "data", "table_s$(s)_p$(p).json"), s)
RK2 = RevKernel2(K); x = 0.4 .* sin.(1.0 .+ (0:s*(s-1)÷2+s-1))
io = IOBuffer()
code_llvm(io, resjac_rev2!, typeof.((K.r, RK2.JT, K.P, RK2.LAM, RK2.gA, RK2.At, x, s, K.kind, K.out, K.lft,
    K.rgt, K.sel, K.w, K.c0, RK2.ptr, RK2.nodes))); ir = String(take!(io))
for pat in ("<2 x double>", "<4 x double>", "<8 x double>", "fmul fast", "call void @j_throw_boundserror", "@ijl_bounds_error")
    println(rpad(pat, 34), count(pat, ir))
end
