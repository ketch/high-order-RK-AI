# debug: one residual evaluation and one Jacobian for d9end.jl
empty!(ARGS); push!(ARGS, "1", "0", "1"); include("d9end.jl")
w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); Z = endof(w[24:29]); F7 = [Z.nu[9], Z.nu[10], Z.n11, Z.n12]; F8 = [Z.n11, Z.n12]
println(stres(F7, F8, 8, 0.3, 0.1)[1])
f = u -> stres(F7, F8, 8, u[1], u[2])[1]
try; println(ForwardDiff.jacobian(f, [0.3, 0.1])); catch e; showerror(stdout, e); println(); end
f9 = u -> stres(F8, Vector{Float64}[], 9, u[1], u[2])[1]
try; println(f9([0.3, 0.1])); println(ForwardDiff.jacobian(f9, [0.3, 0.1])); catch e; showerror(stdout, e); println(); end
