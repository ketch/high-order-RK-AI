# High-precision refinement of candidates of rkn_ns2.jl in its reduced (structured) parametrization z.
# The structure (mode) is kept exactly, so singular directions caused by it (e.g. d_2 = 0) are removed, and
# Levenberg-Marquardt with mu = ||r||^2 (raised by 100x until the residual decreases) converges fast to a regular
# solution.  At the end the FULL residual (all SN-tree conditions, gamma-scaled, exact right-hand sides) is evaluated
# in BigFloat, and a method file is written if it is below 1e-40.
# Usage: julia refine_z.jl progexact p s mode bits maxit outdir cand1 [cand2 ...]
#   progexact: progs/exact_full_<p>.txt from rkn_prog_exact.py.
using LinearAlgebra, ForwardDiff, Printf
const RZ_ARGS = copy(ARGS)
empty!(ARGS); append!(ARGS, [RZ_ARGS[1], RZ_ARGS[2], RZ_ARGS[3], "0", "0", "1", "Z", RZ_ARGS[7], RZ_ARGS[4]])
include("rkn_ns2.jl")
@assert EXACT "refine_z.jl needs the exact program file"
const rbits = parse(Int, RZ_ARGS[5]); const rmaxit = parse(Int, RZ_ARGS[6]); const routdir = RZ_ARGS[7]
setprecision(BigFloat, rbits)
function zfromx(x)
    A = zeros(BigFloat, s, s); q = 0
    for i in 1:s, j in 1:i-1; q += 1; A[i, j] = x[q]; end
    c = x[NA+1:NA+s]; d = x[NA+s+1:NA+2s]; b = x[NA+2s+1:NA+3s]
    vcat([A[i, j] for (i, j) in freeA], c[freec], d[freed], b[freeb])
end
for fn in RZ_ARGS[8:end]
    L = readlines(fn); x = parse.(BigFloat, split(L[2]))
    z = zfromx(x)
    # consistency: rebuilding from z must reproduce x (the candidate satisfies the structure exactly in double)
    dev = maximum(abs, xvec(build(z)) .- x)
    r = fz(z); nr = norm(r); hist = [Float64(nr)]
    tol = BigFloat(10)^(-(round(Int, rbits * log10(2)) - 20))
    for it in 1:rmaxit
        nr < tol && break
        J = ForwardDiff.jacobian(fz, z); JtJ = J' * J; g = J' * r
        mu = nr^2; ok = false
        for tries in 1:40
            zn = z - (JtJ + mu * I) \ g; rn = fz(zn); nrn = norm(rn)
            if nrn < nr; z, r, nr = zn, rn, nrn; ok = true; break; end
            mu *= 100
        end
        push!(hist, Float64(nr))
        ok || break
    end
    A, c, d, b = build(z); rf = resid(A, c, d, b, false); full = maximum(abs, rf)
    Jf = Float64.(ForwardDiff.jacobian(fz, z)); sv = svdvals(Jf); rk = count(>(1e-10 * sv[1]), sv)
    println("== $fn  (structure deviation of the candidate $(Float64(dev)))")
    println("   reduced residual history: ", join([@sprintf("%.1e", h) for h in hist], " "))
    println(@sprintf("   full max residual %.3e; max|x| %.4g; reduced Jacobian %d x %d, rank %d (rel 1e-10), smallest sv %.2e",
                     Float64(full), Float64(maximum(abs, xvec((A, c, d, b)))), size(Jf)..., rk, sv[end]))
    println("   c = ", join([@sprintf("%.12f", Float64(v)) for v in c], " "))
    if full < BigFloat(10)^(-40)
        out = joinpath(routdir, replace(basename(fn), r"^(raw|cand)_" => ""))
        open(out, "w") do f
            println(f, "# explicit RKN method for y'' = f(t, y), order $p (all SN-tree conditions), $s stages")
            println(f, "# source: $(basename(fn)), structure '$(RZ_ARGS[4])'; refine_z.jl ($rbits bits): full max residual (gamma-scaled) ", @sprintf("%.3e", Float64(full)))
            println(f, "# lines: \"a i j value\" (abar, strictly lower), \"c i value\", \"d i value\" (weights of y'), \"b i value\" (weights of y = bbar)")
            for i in 1:s, j in 1:i-1; println(f, "a $i $j ", string(round(A[i, j], sigdigits = 80))); end
            for i in 1:s; println(f, "c $i ", string(round(c[i], sigdigits = 80))); end
            for i in 1:s; println(f, "d $i ", string(round(d[i], sigdigits = 80))); end
            for i in 1:s; println(f, "b $i ", string(round(b[i], sigdigits = 80))); end
        end
        println("   METHOD written to $out")
    else
        println("   not converged: not a method (near-miss or slow convergence)")
    end
    flush(stdout)
end
