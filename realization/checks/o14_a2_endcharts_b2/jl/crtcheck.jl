# Consistency: R_int mod p equals the independently computed DELTA*R mod p for a prime not used in the CRT.
#   julia crtcheck.jl <i> <p>
using Nemo
i = parse(Int, ARGS[1]); p = parse(Int, ARGS[2])
R = [parse(BigInt, l) for l in readlines("runs/chart$i/Rint.txt")]
v = [parse(BigInt, s) for s in split(readline("runs/chart$i/R_p$p.txt"))]
ok = all(mod(R[j], p) == (j <= length(v) ? v[j] : 0) for j in 1:length(R)) && all(iszero, v[length(R)+1:end])
println("chart $i: R_int mod $p equals the separate modular run: $ok")
