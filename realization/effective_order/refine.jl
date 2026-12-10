# Refine solutions from eosearch.jl in BigFloat and write method files.
#
# Levenberg-Marquardt steps with mu = ||r||^2 (Yamashita-Fukushima; quadratic convergence also onto
# non-isolated solution sets), exact Jacobian by ForwardDiff on BigFloat.
#
# Usage: julia refine.jl trees.json s solfile outdir tag [bits=480] [maxsol=1000000] [modm modr]
# Writes outdir/s{s}_p{p}_eff_{tag}_{k}.txt for each solution refined to max residual < 1e-60, with lines
#   a i j value / b i value / beta <tree> value     (trees as nested brackets, [] = one vertex)
# and prints a summary line per solution.

include(joinpath(@__DIR__, "eosearch.jl"))

function treestr(D, t)
    "[" * join(treestr(D, c) for c in D.children[t]) * "]"
end

function refine_one(x0::Vector{BigFloat}, D, s; maxit = 80, target = big"1e-90")
    # Levenberg-Marquardt with an acceptance test: mu starts at ||r||^2 (Yamashita-Fukushima, quadratic
    # convergence also onto non-isolated solution sets); a step is accepted only if ||r||_2 decreases,
    # otherwise mu is multiplied by 100 (Jacobian kept).
    nx = length(x0); x = copy(x0)
    r = zeros(BigFloat, D.nt); rn = similar(r)
    g! = (rr, y) -> resid!(rr, y, D, s, true)
    hist = Float64[]
    g!(r, x)
    for it in 1:maxit
        nr = maximum(abs, r); push!(hist, Float64(nr))
        nr < target && return x, nr, hist
        it >= 6 && nr > big"1e-15" && return x, nr, hist    # genuine solutions reach 1e-19 within 4-5 steps
        it >= 12 && nr > big"1e-25" && return x, nr, hist   # not converging quadratically: give up
        it >= 40 && nr > big"1e-40" && return x, nr, hist
        J = ForwardDiff.jacobian(g!, zeros(BigFloat, D.nt), x)
        F = sum(abs2, r)
        mu = F
        accepted = false
        for trial in 1:30
            Jaug = vcat(J, sqrt(mu) * Matrix{BigFloat}(I, nx, nx))
            dx = -(qr(Jaug) \ vcat(r, zeros(BigFloat, nx)))
            xn = x .+ dx
            g!(rn, xn)
            if sum(abs2, rn) < F
                x = xn; r .= rn; accepted = true; break
            end
            mu *= 100
        end
        accepted || return x, maximum(abs, r), hist
    end
    x, maximum(abs, r), hist
end

function main_refine()
    fn = ARGS[1]; s = parse(Int, ARGS[2]); solfile = ARGS[3]; outdir = ARGS[4]; tag = ARGS[5]
    bits = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 480
    maxsol = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 1000000
    modm = length(ARGS) >= 9 ? parse(Int, ARGS[8]) : 1     # process solutions k with k % modm == modr
    modr = length(ARGS) >= 9 ? parse(Int, ARGS[9]) : 0
    setprecision(BigFloat, bits)
    D, nx = load_trees(fn, s)
    nab = s * (s - 1) ÷ 2 + s
    mkpath(outdir)
    lines = readlines(solfile)
    k = 0
    for (li, ln) in enumerate(lines)
        startswith(ln, "#") && continue
        k += 1; k > maxsol && break
        k % modm == modr || continue
        hdr = li > 1 ? lines[li-1] : ""
        x0 = parse.(BigFloat, split(ln))
        length(x0) == nx || (println("skip $k: length"); continue)
        x, nr, hist = refine_one(x0, D, s)
        mc = maximum(abs, x[1:nab]); mb = maximum(abs, x[nab+1:end]; init = big(0.0))
        dist = maximum(abs, x .- x0)
        @printf("sol %d res %.3e maxAb %.4g maxbeta %.3g moved %.2e its %d hist %s\n", k, Float64(nr),
                Float64(mc), Float64(mb), Float64(dist), length(hist),
                join([@sprintf("%.0e", h) for h in hist[1:min(end, 12)]], ","))
        if nr < big"1e-60"
            fo = joinpath(outdir, "s$(s)_p$(D.p)_eff_$(tag)_$(k).txt")
            open(fo, "w") do io
                println(io, "# explicit RK, s = $s stages, effective order $(D.p) (numerical, refined in BigFloat $bits bits)")
                println(io, "# source: eosearch.jl random start ($(strip(hdr, ['#', ' ']))), refined by refine.jl")
                println(io, "# max |gamma(t) * ((alpha*beta)(t) - (beta*e)(t))| over |t| <= $(D.p): $(Float64(nr))")
                println(io, "# convention: alpha then beta equals beta then exact flow; beta([]) = 0, beta = 0 on order-$(D.p) trees")
                println(io, "# max |A|,|b| = $(Float64(mc)); max |beta| = $(Float64(mb))")
                q = 0
                for i in 2:s, j in 1:i-1
                    q += 1; println(io, "a $i $j ", string(x[q]))
                end
                for i in 1:s
                    println(io, "b $i ", string(x[q+i]))
                end
                for t in 1:D.nt
                    D.bidx[t] > 0 && println(io, "beta ", treestr(D, t), " ", string(x[D.bidx[t]]))
                end
            end
        end
        flush(stdout)
    end
end

main_refine()
