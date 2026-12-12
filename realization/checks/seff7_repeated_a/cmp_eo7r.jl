# cmp_eo7r.jl (check A of seff7_repeated, 2026-12-12): exercise eo7r.jl's substitution and residual on a stored
# method, for the comparison with the own Python code mpcheck.py (cmp_rows.py).
# Usage: julia cmp_eo7r.jl EO7R_DIR TABS.json METHOD_FILE i j OUTPREFIX
# For mode in (full, d1):
#   1. z = zfromtab(A, b) (+ stored beta); report max|tableau(z) - (A, b)| (substitution reproduces the method) and
#      the BigFloat and Float64 residual of eo7r.jl at z (positive control);
#   2. z2 = z + 1e-3 * noise (unknowns only); A2, b2 = tableau(z2): report |c_i - c_j|, D(1) defect (mode d1), and
#      write A2, b2, beta and the 85 residual rows of eo7r.jl to OUTPREFIX_<mode>.txt (compared row by row with the
#      own code; a non-solution, so the rows are O(1e-3), not ~0);
#   3. negative control: a_(j,j-1) of the stored method changed by 1e-10 (then z from zfromtab): residual.
include(joinpath(ARGS[1], "eo7r.jl"))
using Printf, Random, LinearAlgebra
setprecision(BigFloat, 256)
Tb = load(ARGS[2]); s = Tb.s
D = JSON.parsefile(ARGS[2])
fn = ARGS[3]; ri = parse(Int, ARGS[4]); rj = parse(Int, ARGS[5]); pre = ARGS[6]
lines = [split(l) for l in eachline(fn) if !startswith(l, "#") && !isempty(strip(l))]
cplx = length(lines[1]) == 5
val(w) = cplx ? complex(parse(BigFloat, w[end-1]), parse(BigFloat, w[end])) : parse(BigFloat, w[end])
T = cplx ? Complex{BigFloat} : BigFloat
A = zeros(T, s, s); b = zeros(T, s); be = T[]; bnames = String[]
for w in lines
    if w[1] == "a"
        A[parse(Int, w[2]), parse(Int, w[3])] = val(w)
    elseif w[1] == "b"
        b[parse(Int, w[2])] = val(w)
    else
        push!(be, val(w)); push!(bnames, w[2])
    end
end
br(x) = replace(x, "(" => "[", ")" => "]", "," => "", " " => "")
@assert bnames == [br(D["trees"][t]) for t in Tb.btrees] "beta order differs from btrees"
rng = MersenneTwister(7)
for mode in (:full, :d1)
    cfg = Cfg(mode = mode, ri = ri, rj = rj)
    zAb = zfromtab(A, b, s, cfg); z = vcat(zAb, be)
    @assert length(zAb) == nAbpar(s, cfg)
    A1, b1, k = tableau(z, s, cfg)
    dtab = max(maximum(abs, A1 - A), maximum(abs, b1 - b))
    r = zeros(T, length(Tb.tm)); resid!(r, z, Tb, cfg)
    zf = cplx ? ComplexF64.(z) : Float64.(z)
    rf = zeros(eltype(zf), length(Tb.tm)); resid!(rf, zf, Tb, cfg)
    @printf("%s mode %s: nAb %d; max|tableau(zfromtab(A,b)) - (A,b)| %.2e; residual BigFloat %.2e, Float64 %.2e\n",
            basename(fn), mode, length(zAb), Float64(dtab), Float64(maximum(abs, r)), Float64(maximum(abs, rf)))
    # perturbed point (unknowns only)
    z2 = copy(z)
    for q in 1:length(zAb)
        z2[q] += T(1e-3) * (cplx ? complex(randn(rng), randn(rng)) : randn(rng))
    end
    A2, b2, _ = tableau(z2, s, cfg)
    c2 = vec(sum(A2, dims = 2))
    d1 = maximum(abs, transpose(b2) * (A2 + Diagonal(c2) - I))
    r2 = zeros(T, length(Tb.tm)); resid!(r2, z2, Tb, cfg)
    @printf("   perturbed z: |c_i - c_j| %.2e, upper part of A %.1e, D(1) defect %.2e, |sum b - 1| %.2e, c_s %s, max row %.2e\n",
            Float64(abs(c2[ri] - c2[rj])), Float64(maximum(abs, triu(A2))), Float64(d1), Float64(abs(sum(b2) - 1)),
            string(Float64(real(c2[s]))), Float64(maximum(abs, r2)))
    fmt(x) = cplx ? string(real(x)) * " " * string(imag(x)) : string(x)
    open(pre * "_$(mode).txt", "w") do io
        println(io, "# perturbed point from eo7r.jl mode $mode rep $ri,$rj of $(basename(fn)); rows = eo7r.jl residual rows")
        println(io, "# repeated node c_$ri = c_$rj")
        for i in 2:s, j in 1:i-1
            println(io, "a $i $j ", fmt(A2[i, j]))
        end
        for i in 1:s
            println(io, "b $i ", fmt(b2[i]))
        end
        for (k, t) in enumerate(Tb.btrees)
            println(io, "beta ", bnames[k], " ", fmt(z2[length(zAb)+k]))
        end
        for (q, row) in enumerate(D["rows"])
            println(io, "row ", D["trees"][row["tree"]] |> br, " ", row["gam"], " ", fmt(r2[q]))
        end
    end
    # negative control on the stored method
    A3 = copy(A); A3[rj, rj-1] += T(1e-10)
    z3 = vcat(zfromtab(A3, b, s, cfg), be)
    r3 = zeros(T, length(Tb.tm)); resid!(r3, z3, Tb, cfg)
    A3b, _, _ = tableau(z3, s, cfg); c3 = vec(sum(A3b, dims = 2))
    @printf("   negative control a_%d%d += 1e-10: residual %.2e (|c_i - c_j| after substitution %.1e)\n", rj, rj - 1,
            Float64(maximum(abs, r3)), Float64(abs(c3[ri] - c3[rj])))
end
