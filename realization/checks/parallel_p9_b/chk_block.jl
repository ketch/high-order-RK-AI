# Independent check (checker B) of the BLOCK=1, XICV=1 points k17, k23 of realization/parallel/p9/NOTES.md, Section 3.2.
#
# Model (written from the description in NOTES.md; only the storage order of the unknowns is taken from p9/cfree.jl):
#   16 "c-free" stages (stage 1 removed), two per level, levels 1..8 (stages 2k-1, 2k on level k).
#   Cm = block diagonal, level-k block [d1 f; e d2] in the basis (2k-1, 2k); A' strictly "level-lower";
#   start vector xi = Cm * v. Conditions: b' W xi = tau(W) for every word W in {A', Cm} with |W| <= 7 (255 words),
#   tau(W) = int_0^1 (W applied to t), where C acts as multiplication by t and A as integration from 0.
# Storage order of z (176 numbers): d (16), b (16), A entries (i, j) with level(j) < level(i), i outer, j inner (112),
#   v (16), e (8), f (8); here d_i is the diagonal entry of Cm for stage i.
#
# Usage: julia chk_block.jl file bits newton_iters nperturb delta seed
#   Prints the residual and the level blocks of the point read, refines with damped Gauss-Newton at `bits`
#   (own code; regularized normal equations), prints the blocks again, then makes `nperturb` random perturbations
#   of relative size `delta`, re-converges each, and prints the level-1 block of each limit.
using LinearAlgebra, ForwardDiff, Printf, Random

const S = 16; const NL = 8
const lev = [div(i + 1, 2) for i in 1:S]
const apos = [(i, j) for i in 1:S for j in 1:S if lev[j] < lev[i]]
const NZ = 2S + length(apos) + S + 2NL

# words of length <= 7, stored as (parent, letter) with letter 0 = C, 1 = A (W = letter * parent)
function mkwords(maxlen)
    W = [(0, -1)]; len = [0]; kap = [big(1) // 1]; deg = [1]   # W applied to t = kap * t^deg
    for l in 1:maxlen, k in findall(==(l - 1), len)
        for x in (0, 1)
            push!(W, (k, x)); push!(len, l)
            push!(kap, x == 0 ? kap[k] : kap[k] / (deg[k] + 1)); push!(deg, deg[k] + 1)
        end
    end
    tau = [kap[k] / (deg[k] + 1) for k in eachindex(W)]
    W, tau
end
const WORDS, TAU = mkwords(7)
@assert length(WORDS) == 255

function unpackz(z::AbstractVector{T}) where T
    d = z[1:S]; b = z[S+1:2S]; A = zeros(T, S, S)
    for (q, (i, j)) in enumerate(apos); A[i, j] = z[2S+q]; end
    o = 2S + length(apos); v = z[o+1:o+S]; e = z[o+S+1:o+S+NL]; f = z[o+S+NL+1:o+S+2NL]
    Cm = zeros(T, S, S)
    for i in 1:S; Cm[i, i] = d[i]; end
    for k in 1:NL; Cm[2k, 2k-1] = e[k]; Cm[2k-1, 2k] = f[k]; end
    Cm, A, b, v
end

function resid(z::AbstractVector{T}) where T
    Cm, A, b, v = unpackz(z); cols = Vector{Vector{T}}(undef, length(WORDS)); cols[1] = Cm * v
    for k in 2:length(WORDS)
        par, x = WORDS[k]; cols[k] = (x == 0 ? Cm : A) * cols[par]
    end
    [dot(b, cols[k]) / T(TAU[k]) - 1 for k in eachindex(WORDS)]
end

function blocks(z; io = stdout)
    Cm, A, b, v = unpackz(z)
    for k in 1:NL
        B = Cm[2k-1:2k, 2k-1:2k]; tr = B[1, 1] + B[2, 2]; dt = det(B); disc = tr^2 - 4dt
        @printf(io, "  L%d |B| %.3e  trace %+.3e  det %+.3e  disc %+.3e  rel.disc %+.3e  |B^2| %.3e  |xi_L| %.3e\n",
                k, Float64(norm(B)), Float64(tr), Float64(dt), Float64(disc), Float64(disc / (abs(B[1,1]) + abs(B[2,2]) + 1e-300)^2),
                Float64(norm(B * B)), Float64(norm(B * v[2k-1:2k])))
    end
end

function newton!(z, iters; tol = BigFloat(2)^(-0.9 * precision(BigFloat)), verbose = true, mu0 = BigFloat(10)^-30)
    # Levenberg-Marquardt with adaptive damping mu (relative to max diag of J'J); mu0 = 1e-30 gives plain Gauss-Newton
    # (minimum-norm-like step) near a solution.
    r = resid(z); res = maximum(abs, r); mu = mu0
    for it in 1:iters
        res < tol && break
        J = ForwardDiff.jacobian(resid, z); G = J' * J; g = J' * r; D = maximum(abs, diag(G)); ok = false
        for _ in 1:40
            dz = cholesky(Symmetric(G + mu * D * I)) \ g; znew = z .- dz; rnew = resid(znew)
            if sum(abs2, rnew) < sum(abs2, r)
                verbose && @printf("    it %2d  res %.3e -> %.3e  |dz| %.2e  mu %.1e\n", it, Float64(res),
                                   Float64(maximum(abs, rnew)), Float64(norm(dz)), Float64(mu))
                z .= znew; r = rnew; res = maximum(abs, r); mu = max(mu / 100, BigFloat(10)^-30); ok = true; break
            end
            mu *= 10
        end
        flush(stdout)
        ok || (println("    no decrease; stop"); break)
    end
    res
end

function main()
    file = ARGS[1]; bits = parse(Int, ARGS[2]); iters = parse(Int, ARGS[3]); np = parse(Int, ARGS[4])
    delta = parse(Float64, ARGS[5]); seed = parse(Int, ARGS[6])
    setprecision(BigFloat, bits)
    z0 = parse.(BigFloat, readlines(file)); @assert length(z0) == NZ
    @printf("%s: %d unknowns, %d conditions, read at %d bits\n", file, NZ, length(WORDS), bits)
    @printf("residual as read %.3e, max|z| %.3g\n", Float64(maximum(abs, resid(z0))), Float64(maximum(abs, z0)))
    blocks(z0)
    z = copy(z0); println("refining at $bits bits:")
    res = newton!(z, iters)
    @printf("refined: residual %.3e, distance moved %.3e\n", Float64(res), Float64(norm(z - z0)))
    blocks(z); flush(stdout)
    J = Float64.(ForwardDiff.jacobian(resid, z)); sv = svdvals(J)
    @printf("Jacobian (float64 copy): rank %d (tol 1e-10*s1) of %d; s1 %.3e; s at rank: %s\n", count(>(1e-10 * sv[1]), sv),
            NZ, sv[1], string(round.(sv[max(1, count(>(1e-10 * sv[1]), sv) - 2):min(end, count(>(1e-10 * sv[1]), sv) + 2)], sigdigits = 3)))
    open(file * ".chkB$(bits)", "w") do io; for x in z; println(io, string(x)); end; end
    rng = MersenneTwister(seed)
    for t in 1:np
        zp = z .* (1 .+ delta .* BigFloat.(randn(rng, NZ)))
        @printf("perturbation %d (relative size %.1e): start residual %.3e\n", t, delta, Float64(maximum(abs, resid(zp))))
        res = newton!(zp, parse(Int, get(ENV, "PITERS", "80")); mu0 = BigFloat(10)^-6)
        Cm, = unpackz(zp); B = Cm[1:2, 1:2]
        @printf("  converged residual %.3e, distance from refined point %.3e\n", Float64(res), Float64(norm(zp - z)))
        blocks(zp); flush(stdout)
    end
end
main()
