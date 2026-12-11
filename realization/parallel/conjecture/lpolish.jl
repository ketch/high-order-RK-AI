# Polish a float64 solution of lsearch.jl (linear order p on a schedule) in BigFloat arithmetic.
# Gauss-Newton: residual and Jacobian in BigFloat (lincond.jl); the step solves J dz = r in the least-squares sense
# with the truncated SVD of Float64(J) (rank: singular values above RTOL * largest) followed by iterative refinement
# with BigFloat residuals J dz - r (so the step is accurate to BigFloat precision on the range of J); step halving.
# Quadratic decrease of the residual to ~10^(-0.8*digits) is the evidence of a nearby regular solution [N].
# Usage: julia --project=ENV lpolish.jl p widths solfile outfile [BITS] [ITERS] [RTOL]
# Writes "a i j value" / "b i value" with a # header; errors out (fail fast) if the final residual is not small.
using LinearAlgebra, Printf
include(joinpath(@__DIR__, "lincond.jl"))
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ",")); solfile = ARGS[3]; outfile = ARGS[4]
bits = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 256
iters = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 25
rtol = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : 1e-11
setprecision(BigFloat, bits)
s, step, free = schedule_free(widths)
L = LinCond(p, s, free); nz = nunk(L); nt = ncond(L)
x0 = parse.(Float64, readlines(solfile)); @assert length(x0) == s * (s - 1) ÷ 2 + s
zf = x_to_z(L, x0)
@assert z_to_x(L, zf) == x0 "solution violates the schedule mask"
z = BigFloat.(zf)
r = zeros(BigFloat, nt); J = zeros(BigFloat, nt, nz)
digits10 = bits * log10(2)
hist = Float64[]
# Each iteration: if the singular values of J (float64 SVD) have a gap of >= 2 decades, a truncated Gauss-Newton
# step at that rank, refined in BigFloat (quadratic convergence near a regular solution is the evidence sought);
# otherwise, or if that step does not reduce the 2-norm of r, Levenberg-Marquardt steps dz = V diag(S/(S^2+lam)) U' r
# (lam decreased after a success, increased after a failure).
lam = 1e-12
for it in 1:iters
    resjac!(r, J, L, z); res = maximum(abs, r); r2 = norm(r); push!(hist, Float64(res))
    F = svd(Float64.(J))
    @printf("iter %2d  max|res| %.3e  2-norm %.3e  lam %.1e  sv[1] %.2e  #sv>1e-10*sv1 %d of %d  max|z| %.3g\n", it, Float64(res),
            Float64(r2), lam, F.S[1], count(>(1e-10 * F.S[1]), F.S), nz, Float64(maximum(abs, z)))
    flush(stdout)
    res < BigFloat(10)^(-0.9 * digits10) && break
    z0 = copy(z); ok = false
    # rank from the largest gap (>= 2 decades) in the singular values (floored at 1e-17 S1): truncated Gauss-Newton step,
    # refined in BigFloat, with step halving; if there is no clear gap, damped (LM) steps.
    ls = log10.(max.(F.S, 1e-17 * F.S[1]))
    gi = length(ls) > 1 ? argmax(ls[1:end-1] .- ls[2:end]) : 0
    gap = gi > 0 ? ls[gi] - ls[gi+1] : 0.0
    if gap >= 2
        rk = gi
        PinvT(v) = F.V[:, 1:rk] * ((F.U[:, 1:rk]' * v) ./ F.S[1:rk])
        dz = BigFloat.(PinvT(Float64.(r)))
        for _ in 1:6
            dz .+= BigFloat.(PinvT(Float64.(r .- J * dz)))
        end
        # full step only, accepted if it at least halves the 2-norm (otherwise the point is not in the Newton regime)
        z .= z0 .- dz
        rn = norm(residual!(zeros(BigFloat, nt), L, z))
        ok = rn < r2 / 2
        ok || (z .= z0)
        @printf("   gap step: rank %d (gap %.1f decades), 2-norm -> %.3e, %s\n", rk, gap, Float64(rn), ok ? "accepted" : "rejected")
    end
    for tries in 1:12
        ok && break
        lr = lam * F.S[1]^2
        filt = F.S ./ (F.S .^ 2 .+ lr)
        Pinv(v) = F.V * ((F.U' * v) .* filt)
        dz = BigFloat.(Pinv(Float64.(r)))
        z .= z0 .- dz
        if norm(residual!(zeros(BigFloat, nt), L, z)) < r2
            ok = true; global lam = max(lam / 100, 1e-40); break
        end
        global lam = lam * 100
    end
    if !ok
        z .= z0; println("no decrease; stop"); break
    end
end
resjac!(r, J, L, z); res = maximum(abs, r)
println("final max|res| ", Float64(res), "  history ", join([@sprintf("%.1e", h) for h in hist], " "))
@assert res < BigFloat(10)^(-0.8 * digits10) "polishing failed: max residual $(Float64(res))"
sv = svdvals(Float64.(J)); println("Jacobian numerical rank (1e-10 rel.) ", count(>(1e-10 * sv[1]), sv), " of ", nz)
A, b = unpack(L, z)
lev = zeros(Int, s)
for i in 2:s
    lev[i] = maximum([lev[j] + 1 for j in 1:i-1 if A[i, j] != 0]; init = 0)
end
sizes = [count(==(l), lev) for l in 0:maximum(lev)]
ndig = floor(Int, 0.8 * digits10)
fmt = Printf.Format("%.$(ndig - 1)e")
open(outfile, "w") do io
    println(io, "# explicit RK, $s stages, linear order $p (all $nt caterpillar conditions b w 1 of order <= $p; NOT tested for classical order), depth $(maximum(lev)+1); levels $(lev)")
    println(io, "# level sizes $(sizes); schedule widths (steps 1..$(length(widths))) $(widths); runs in $(length(widths)+1) steps on $(maximum(widths)) processors")
    println(io, "# max relative residual of the caterpillar conditions after BigFloat Gauss-Newton ($bits bits): $(@sprintf("%.2e", Float64(res))); stored with $ndig digits")
    println(io, "# source: realization/parallel/conjecture/lsearch.jl + lpolish.jl, from $(basename(solfile)); max |a_ij| $(@sprintf("%.3g", Float64(maximum(abs, A)))), max |b_i| $(@sprintf("%.3g", Float64(maximum(abs, b))))")
    for i in 2:s, j in 1:i-1
        A[i, j] != 0 && println(io, "a $i $j ", Printf.format(fmt, A[i, j]))
    end
    for i in 1:s
        println(io, "b $i ", Printf.format(fmt, b[i]))
    end
end
println("levels ", lev, " sizes ", sizes, " -> ", outfile)
