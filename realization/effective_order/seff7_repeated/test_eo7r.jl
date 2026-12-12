# Tests of eo7r.jl (repeated-node substitution). Usage: julia test_eo7r.jl tabs/ K3_line42.ref
# 1. random z: tableau has c_i = c_j exactly, A strictly lower, D(1) (b^T (A + C - I) = 0, sum b = 1, c_s = 1) in
#    mode d1, for every allowed pair, s = 7 and 8; zfromtab(tableau(z)) = z.
# 2. residual of eo7r (any mode, rep) equals the residual of eo7.jl mode full (no rep) on the same tableau.
# 3. hinge row of the pair (i, j) is zero, others as in eo7.jl.
# 4. at the (8, 7) control K3.sol.line42.ref (c_2 = c_3): residual in rep=2,3 modes full and d1, Float64 and BigFloat.
include(joinpath(@__DIR__, "eo7r.jl"))
module Orig
    include(joinpath(@__DIR__, "eo7.jl"))
end
using Printf, Random
rng = MersenneTwister(1)
tabdir = ARGS[1]
maxerr = Dict{String, Float64}()
upd(k, v) = (maxerr[k] = max(get(maxerr, k, 0.0), v))
for s in (7, 8)
    Tb = load(joinpath(tabdir, "s$(s)p7.json")); To = Orig.load(joinpath(tabdir, "s$(s)p7.json"))
    nbe = length(Tb.btrees)
    for mode in (:full, :d1), ri in 1:s-1, rj in ri+1:s
        (ri, rj) == (1, 2) && continue
        mode == :d1 && rj == s && !(2 <= ri <= s - 2) && continue
        cfg = Cfg(mode = mode, ri = ri, rj = rj, delta = 1e-3, R = 100.0)
        for trial in 1:3
            nAb = nAbpar(s, cfg)
            z = vcat(0.5 .* randn(rng, nAb), 0.3 .* randn(rng, nbe))
            A, b, k = tableau(z, s, cfg)
            @assert k == nAb
            c = vec(sum(A, dims = 2))
            upd("c_i - c_j", abs(c[ri] - c[rj]))
            upd("upper part of A", maximum(abs, triu(A)))
            if mode == :d1
                upd("D(1) defect", maximum(abs, transpose(b) * (A + Diagonal(c) - I)))
                upd("sum b - 1", abs(sum(b) - 1)); upd("c_s - 1", abs(c[s] - 1))
            end
            z2 = zfromtab(A, b, s, cfg)
            upd("zfromtab roundtrip", maximum(abs, z2 .- z[1:nAb]) / max(1, maximum(abs, z)))
            # residual vs original (mode full, no rep, no hinge) on the same tableau
            co = Orig.Cfg(mode = :full)
            zo = vcat(Orig.zfromtab(A, b, s, co), z[nAb+1:end])
            ro = zeros(length(To.tm)); Orig.resid!(ro, zo, To, co)
            r = zeros(length(Tb.tm) + npen(s, cfg)); resid!(r, z, Tb, cfg)
            upd("residual vs eo7.jl (rel)", maximum(abs, r[1:length(Tb.tm)] .- ro) / max(1, maximum(abs, ro)))
            # hinge rows vs eo7.jl with delta, R
            co2 = Orig.Cfg(mode = :full, delta = 1e-3, R = 100.0)
            # make the rep pair gap tiny in the original: hinge row of pair (ri, rj) is huge there, zero here
            ro2 = zeros(length(To.tm) + Orig.npen(s, co2)); Orig.resid!(ro2, zo, To, co2)
            q0 = length(Tb.tm); q = q0; dif = 0.0; repzero = true
            for i in 1:s, j in i+1:s
                q += 1
                if (i, j) == (ri, rj)
                    repzero &= r[q] == 0
                else
                    dif = max(dif, abs(r[q] - ro2[q]))
                end
            end
            dif = max(dif, maximum(abs, r[q+1:end] .- ro2[q+1:end]))
            upd("hinge rows vs eo7.jl (other pairs)", dif); upd("hinge row of rep pair nonzero", repzero ? 0.0 : 1.0)
        end
    end
end
for (k, v) in sort(collect(maxerr))
    @printf("%-40s %.2e\n", k, v)
end
# control point
Tb = load(joinpath(tabdir, "s8p7.json")); s = 8
A = zeros(BigFloat, s, s); b = zeros(BigFloat, s); be = BigFloat[]
setprecision(BigFloat, 256)
for l in eachline(ARGS[2])
    (startswith(l, "#") || isempty(strip(l))) && continue
    w = split(l)
    w[1] == "a" && (A[parse(Int, w[2]), parse(Int, w[3])] = parse(BigFloat, w[4]))
    w[1] == "b" && (b[parse(Int, w[2])] = parse(BigFloat, w[3]))
    w[1] == "beta" && push!(be, parse(BigFloat, w[3]))
end
for mode in (:full, :d1), T in (Float64, BigFloat)
    cfg = Cfg(mode = mode, ri = 2, rj = 3)
    z = vcat(T.(zfromtab(A, b, s, cfg)), T.(be))
    r = zeros(T, length(Tb.tm)); resid!(r, z, Tb, cfg)
    A2, b2, _ = tableau(z, s, cfg)
    rd, sd, rgap = repdiag(A2, Tb, 2, 3)
    @printf("K3 line42, rep=2,3, mode %s, %s: residual %.2e, |b - b_stored| %.1e, rd %.3e sd %.3e\n", mode, T,
            Float64(maximum(abs, r)), Float64(maximum(abs, b2 .- T.(b))), rd, sd)
end
# negative control: perturb a_32 by 1e-8
cfg = Cfg(mode = :full, ri = 2, rj = 3); A3 = copy(A); A3[3, 2] += big"1e-8"
z = vcat(zfromtab(A3, b, s, cfg), be); r = zeros(BigFloat, length(Tb.tm)); resid!(r, z, Tb, cfg)
@printf("negative control (a_32 + 1e-8, a_31 adjusted): residual %.2e\n", Float64(maximum(abs, r)))
