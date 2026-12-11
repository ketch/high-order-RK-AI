# Parts (2) and (3): own Levenberg-Marquardt (SVD of the column-scaled Jacobian, MINPACK-style scaling
# D = running max of column norms; all damping values tried on one SVD; geodesic acceleration with alpha = 0.75 and
# finite-difference step h = 0.1 as in NonlinearSolve's default; damping x2 on rejection, /3 on acceptance), generic
# in the number type.
# Usage:
#   julia lm.jl ctl  SIG K0 K1 MAXIT OUTDIR          p = 12, GBS(2,...,12) exactly on 4,4,4,3,...,3 (placement
#                                                    tie = early), all unknowns + SIG*N(0,1); Float64 LM
#   julia lm.jl cal  K0 K1 MAXIT OUTDIR              p = 10, widths 3^9, GBS(4,6,8,10) (random placement) + 3 extra
#                                                    stages (rows 0.1*N(0,1), b = 0), all unknowns + 0.01*N(0,1);
#                                                    Float64 LM, then 15 Float64x2 LM iterations from each success
#   julia lm.jl calpol K0 K1 DIR                     Float64x2 LM (mu0 = 1e-24, 40 iterations) from the cal successes
#   julia lm.jl xlm  CASE PREC FILE MAXIT OUT [MAXSEC]  extended-precision LM (PREC = 2 or 4 -> Float64x2/x4) from a
#                                                    point file (one unknown per line, z layout of cat.jl);
#                                                    CASE = ctl (p = 12 problem above); env XLAYOUT=1: the file
#                                                    is in the note's x layout; MU0, MUDEC: damping settings
# Log lines: iteration, max|r|, ||r||, mu, max|z|.
using LinearAlgebra, GenericLinearAlgebra, MultiFloats, Random, Printf
BLAS.set_num_threads(1)
include(joinpath(@__DIR__, "cat.jl"))

function lm(P, z::Vector{T}; maxit = 1000, maxsec = Inf, io = stdout, every = 10, tol = 1e-14,
            mu0 = 1e-3, geo = true, alpha = 0.75, h = 0.1, mudec = 3.0) where {T}
    t0 = time()
    r, J = resjac(P, z); f = norm(r); D = zeros(T, length(z)); mu = mu0; stall = 0; it = 0; why = "maxit"
    for outer it in 1:maxit
        D .= max.(D, [norm(view(J, :, e)) for e in 1:length(z)]); Ds = max.(D, T(1e-30))
        F = svd(J ./ transpose(Ds)); S = F.S; Ur = F.U' * r; S1sq = S[1]^2
        acc = false; zt = z; ft = f
        for _ in 1:60
            lam = mu * S1sq; filt = S ./ (S .^ 2 .+ lam)
            dz = -(F.V * (filt .* Ur)) ./ Ds
            if geo   # geodesic acceleration (Transtrum-Sethna): second directional derivative by a finite difference
                rh = residual(P, z .+ T(h) .* dz)
                rvv = (2 / T(h)) .* ((rh .- r) ./ T(h) .- J * dz)
                a = -(F.V * (filt .* (F.U' * rvv))) ./ Ds
                if 2 * norm(a .* Ds) > alpha * norm(dz .* Ds)
                    mu *= 2; continue
                end
                dz = dz .+ a ./ 2
            end
            zt = z .+ dz; rt = residual(P, zt); ft = norm(rt)
            if isfinite(ft) && ft < f
                acc = true; break
            end
            mu *= 2
        end
        if !acc
            why = "nodecrease"; break
        end
        stall = (f - ft) < 1e-4 * f ? stall + 1 : 0
        z = zt; f = ft; mu = max(mu / mudec, 1e-40)
        r, J = resjac(P, z)
        (it % every == 0 || it <= 5) && (println(io, @sprintf("%d %.3e %.3e %.1e %.3e %.0f", it, Float64(maximum(abs, r)),
            Float64(f), Float64(mu), Float64(maximum(abs, z)), time() - t0)); flush(io))
        if maximum(abs, r) < tol
            why = "converged"; break
        end
        if stall >= 100
            why = "stalled"; break
        end
        if time() - t0 > maxsec
            why = "time"; break
        end
    end
    z, it, why, Float64(maximum(abs, r))
end

function ctl_problem()
    step, Aq, bq, _ = gbs_tableau([2, 4, 6, 8, 10, 12], [4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3]; tie = :early, pad = false)
    P = Prob(12, length(bq), schedule_free(step))
    P, pack(P, Aq, bq)
end
# the note's x layout (strict lower A by rows, then b) -> z; fails if a nonzero a_ij lies outside the schedule
function x_to_z(P, x::Vector{T}) where {T}
    s = P.s; A = zeros(T, s, s); q = 0
    for i in 1:s, j in 1:i-1
        q += 1; A[i, j] = x[q]
    end
    @assert length(x) == q + s
    for i in 1:s, j in 1:i-1
        A[i, j] != 0 && @assert (i, j) in P.free "nonzero a_$i$j outside the schedule"
    end
    pack(P, A, x[q+1:end])
end
savez(fn, z) = open(fn, "w") do io
    foreach(v -> println(io, string(BigFloat(v))), z)
end
loadz(fn, T) = [T(parse(BigFloat, l)) for l in eachline(fn) if !isempty(strip(l))]

mode = ARGS[1]
setprecision(BigFloat, 512)
if mode == "ctl"
    sig = parse(Float64, ARGS[2]); k0, k1, maxit = parse.(Int, ARGS[3:5]); out = ARGS[6]; mkpath(out)
    P, zq = ctl_problem(); z0 = Float64.(cvt.(BigFloat, zq))
    println("exact GBS point, Float64-rounded: max|r| = ", maximum(abs, residual(P, z0)))
    for k in k0:k1-1
        rng = MersenneTwister(1000 + k)
        z = z0 .+ sig .* randn(rng, length(z0))
        io = open(joinpath(out, "traj_ctl_k$k.txt"), "w")
        println(io, "# start k=$k sig=$sig: max|r| = ", maximum(abs, residual(P, z)), ", max|z - zGBS| = ", maximum(abs, z - z0))
        mu0 = parse(Float64, get(ENV, "MU0", "1e-3")); mudec = parse(Float64, get(ENV, "MUDEC", "3"))
        println(io, "# mu0 = $mu0, mudec = $mudec")
        t0 = time(); zf, it, why, rmax = lm(P, z; maxit = maxit, io = io, mu0 = mu0, mudec = mudec)
        println(io, "# end $why after $it iterations, max|r| $rmax, $(round(time() - t0)) s, max|z - zGBS| = ", maximum(abs, zf - z0))
        close(io); savez(joinpath(out, "end_ctl_k$k.txt"), zf); savez(joinpath(out, "start_ctl_k$k.txt"), z)
        println("k=$k $why it=$it max|r|=$rmax dist=$(maximum(abs, zf - z0))")
        flush(stdout)
    end
elseif mode == "cal"
    k0, k1, maxit = parse.(Int, ARGS[2:4]); out = ARGS[5]; mkpath(out)
    widths = fill(3, 9)
    for k in k0:k1-1
        rng = MersenneTwister(2000 + k)
        step, Aq, bq, extras = gbs_tableau([4, 6, 8, 10], widths; rng = rng, pad = true)
        P = Prob(10, length(bq), schedule_free(step))
        A = Float64.(cvt.(BigFloat, Aq)); b = Float64.(cvt.(BigFloat, bq))
        for i in extras, j in 1:i-1
            step[j] < step[i] && (A[i, j] = 0.1 * randn(rng))
        end
        z = pack(P, A, b) .+ 0.01 .* randn(rng, nunk(P))
        io = open(joinpath(out, "traj_cal_k$k.txt"), "w")
        t0 = time(); zf, it, why, rmax = lm(P, z; maxit = maxit, io = io, every = 50); dt = time() - t0
        close(io)
        succ = rmax < 1e-10 && maximum(abs, zf) < 1e4
        line = @sprintf("k=%d succ=%d %s it=%d max|r|=%.2e max|z|=%.2e %.0f s", k, succ, why, it, rmax, maximum(abs, zf), dt)
        if succ
            savez(joinpath(out, "sol_cal_k$k.txt"), zf)
            io2 = open(joinpath(out, "xpol_cal_k$k.txt"), "w")
            zx, itx, whyx, rx = lm(P, Float64x2.(zf); maxit = 15, io = io2, every = 1, tol = 1e-28, mu0 = 1e-12)
            close(io2)
            line *= @sprintf(" | Float64x2 LM: %s after %d it, max|r| = %.2e", whyx, itx, rx)
        end
        println(line); flush(stdout)
    end
elseif mode == "calpol"   # Float64x2 LM (mu0 = 1e-24) from the saved order-10 successes: julia lm.jl calpol K0 K1 DIR
    k0, k1 = parse.(Int, ARGS[2:3]); out = ARGS[4]
    step = vcat(0, reduce(vcat, [fill(k, 3) for k in 1:9])); P = Prob(10, 28, schedule_free(step))
    for k in k0:k1-1
        fn = joinpath(out, "sol_cal_k$k.txt"); isfile(fn) || continue
        z = loadz(fn, Float64x2)
        io = open(joinpath(out, "xpol2_cal_k$k.txt"), "w")
        zx, itx, whyx, rx = lm(P, z; maxit = 40, io = io, every = 1, tol = 1e-28, mu0 = 1e-24)
        close(io); savez(joinpath(out, "xpol2_cal_k$k.z"), zx)
        println(@sprintf("k=%d Float64x2 LM from the float64 success: %s after %d it, max|r| %.2e", k, whyx, itx, rx)); flush(stdout)
    end
elseif mode == "xlm"
    case = ARGS[2]; prec = parse(Int, ARGS[3]); fn = ARGS[4]; maxit = parse(Int, ARGS[5]); out = ARGS[6]
    maxsec = length(ARGS) >= 7 ? parse(Float64, ARGS[7]) : Inf
    T = prec == 2 ? Float64x2 : Float64x4
    @assert case == "ctl"
    P, zq = ctl_problem(); zg = cvt.(BigFloat, zq)
    z = loadz(fn, T)
    get(ENV, "XLAYOUT", "0") == "1" && (z = x_to_z(P, z))   # file in the note's x layout
    io = open(out, "w")
    println(io, "# xlm $T from $fn: max|r| = ", Float64(maximum(abs, residual(P, z))), ", max|z - zGBS| = ", Float64(maximum(abs, BigFloat.(z) - zg)))
    flush(io)
    mu0 = parse(Float64, get(ENV, "MU0", "1e-3")); mudec = parse(Float64, get(ENV, "MUDEC", "3"))
    println(io, "# mu0 = $mu0, mudec = $mudec")
    t0 = time(); zf, it, why, rmax = lm(P, z; maxit = maxit, maxsec = maxsec, io = io, every = 1, tol = 1e-28, mu0 = mu0, mudec = mudec)
    println(io, "# end $why after $it iterations, max|r| $rmax, $(round(time() - t0)) s, max|z - zGBS| = ",
        Float64(maximum(abs, BigFloat.(zf) - zg)))
    close(io); savez(out * ".z", zf)
end
