# Extended-precision Levenberg-Marquardt polish for points of lsearch.jl / hsearch.jl (linear order p on a schedule).
# Unlike lpolish.jl (float64 SVD of J, BigFloat residuals), every step here is computed in extended precision:
# Float64x4 (MultiFloats, about 64 digits) for r, J, J'J and its Cholesky factor, so directions of J with singular values
# below 1e-12 |J| (invisible to float64) are resolved. Then up to 3 Gauss-Newton-type steps in BigFloat (BITS bits,
# same normal equations with tiny damping) check that the residual keeps falling quadratically.
# Usage: julia --project=ENV_WITH_MULTIFLOATS mpolish.jl p widths file outfile [ITERS] [BITS]
# Prints the residual history; writes the method (a i j / b i lines) if the final residual is below 1e-50.
using LinearAlgebra, Printf, MultiFloats
include(joinpath(@__DIR__, "lincond.jl"))
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ",")); infile = ARGS[3]; outfile = ARGS[4]
iters = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 60; bits = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 256
setprecision(BigFloat, bits)
const LAM0 = parse(Float64, get(ENV, "LAM0", "1e-6")); const LAMDIV = parse(Float64, get(ENV, "LAMDIV", "10"))   # LM damping: start, divisor after a success
s, step, free = schedule_free(widths); L = LinCond(p, s, free); nz = nunk(L); nt = ncond(L)
x0 = parse.(Float64, readlines(infile)); zf = x_to_z(L, x0); @assert z_to_x(L, zf) == x0

function lmrun(z::Vector{T}, iters, lam0; tol = T(0)) where {T}
    r = zeros(T, nt); J = zeros(T, nt, nz); rt = zeros(T, nt); lam = T(lam0); hist = Float64[]
    resjac!(r, J, L, z); f = norm(r)
    for it in 1:iters
        G = J' * J; g = J' * r; D = Diagonal(max.(diag(G), maximum(diag(G)) * T(1e-30)))
        acc = false
        for _ in 1:40
            C = cholesky(Symmetric(G + lam * D); check = false)
            if issuccess(C)
                dz = C \ g; zt = z .- dz; residual!(rt, L, zt); ft = norm(rt)
                if ft < f
                    z = zt; f = ft; acc = true; lam = max(lam / LAMDIV, T(1e-60)); break
                end
            end
            lam *= 10
        end
        push!(hist, Float64(maximum(abs, rt)))
        @printf("  %s iter %2d  max|res| %.3e  2-norm %.3e  lam %.1e\n", T, it, hist[end], Float64(f), Float64(lam)); flush(stdout)
        acc || (println("  no decrease; stop"); break)
        hist[end] < tol && break
        resjac!(r, J, L, z)
    end
    z, hist
end
t0 = time()
z4, h4 = lmrun(Float64x4.(zf), iters, LAM0; tol = 1e-58)
println("Float64x4 phase: final max|res| ", h4[end], "  (", round(time() - t0, digits = 1), " s)")
zb, hb = lmrun(BigFloat.(z4), 3, 1e-40; tol = 1e-70)
res = hb[end]
println("BigFloat phase: ", join([@sprintf("%.1e", v) for v in hb], " "), "  total ", round(time() - t0, digits = 1), " s")
if res < 1e-50
    A, b = unpack(L, zb)
    lev = zeros(Int, s)
    for i in 2:s
        lev[i] = maximum([lev[j] + 1 for j in 1:i-1 if A[i, j] != 0]; init = 0)
    end
    sizes = [count(==(l), lev) for l in 0:maximum(lev)]
    open(outfile, "w") do io
        println(io, "# explicit RK, $s stages, linear order $p (all $nt caterpillar conditions b w 1 of order <= $p; NOT tested for classical order), depth $(maximum(lev)+1); levels $(lev)")
        println(io, "# level sizes $(sizes); schedule widths (steps 1..$(length(widths))) $(widths); runs in $(length(widths)+1) steps on $(maximum(widths)) processors")
        println(io, "# max relative residual after Float64x4 LM and BigFloat ($bits bits) steps: $(@sprintf("%.2e", res)); history Float64x4 $(join([@sprintf("%.0e", v) for v in h4], " ")) | BigFloat $(join([@sprintf("%.0e", v) for v in hb], " "))")
        println(io, "# source: realization/parallel/conjecture/mpolish.jl from $(basename(infile)); max |a_ij| $(@sprintf("%.3g", Float64(maximum(abs, A)))), max |b_i| $(@sprintf("%.3g", Float64(maximum(abs, b))))")
        fmt = Printf.Format("%.60e")
        for i in 2:s, j in 1:i-1
            A[i, j] != 0 && println(io, "a $i $j ", Printf.format(fmt, A[i, j]))
        end
        for i in 1:s
            println(io, "b $i ", Printf.format(fmt, b[i]))
        end
    end
    println("written ", outfile, "; levels ", sizes)
else
    println("NOT converged (final ", res, ")")
end
