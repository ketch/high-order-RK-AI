# Refine candidates of search.jl in BigFloat (256 bits), full system (A, b, beta; c_2 free), damped Gauss-Newton
# with mu = ||r||^2. Classification: "genuine" = max gamma|E| < 1e-60 reached with the last two ratios
# log(r_{k+1})/log(r_k) >= 1.5 (quadratic-type convergence); "slow" = below 1e-15 but not genuine; else "spurious".
# usage: julia refine.jl s cplx(0|1) FILE.sol [maxcands]   -> FILE.sol.ref (one line per candidate) and
#        FILE.sol.N.txt for each genuine method (layout a i j / b i / beta TREE).
include(joinpath(@__DIR__, "effb.jl"))
using .EffB, Printf, LinearAlgebra
setprecision(BigFloat, 256)
s = parse(Int, ARGS[1]); cplx = ARGS[2] == "1"; fn = ARGS[3]
maxc = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : typemax(Int)
tb = EffB.build_tables(7)
nfull = div(s * (s - 1), 2) + s + length(tb.betaidx)
out = open(fn * ".ref", "w")
hdr = ""
nc = 0
for ln in eachline(fn)
    if startswith(ln, "#")
        global hdr = ln; continue
    end
    global nc += 1
    nc > maxc && break
    v = parse.(BigFloat, split(ln))
    z0 = cplx ? [complex(v[i], v[nfull + i]) for i in 1:nfull] : complex.(v)
    t1 = time()
    z, hist = try
        EffB.refine(z0, s, tb; iters=25, target=big"1e-70", cplx=cplx)
    catch err
        @printf(out, "cand %d [%s] error %s\n", nc, hdr, sprint(showerror, err)[1:min(end, 200)]); flush(out)
        continue
    end
    # genuine: below 1e-60, and from the first value below 1e-15 at most 5 more steps (fast, superlinear
    # convergence; linear convergence at rate 0.1 would need 45)
    i15 = findfirst(<(big"1e-15"), hist)
    fast = i15 !== nothing && hist[end] < big"1e-60" && (length(hist) - i15) <= 5
    cls = fast ? "genuine" : (hist[end] < big"1e-15" ? "slow" : "spurious")
    # diagnostics
    cfg = EffB.Cfg(s, 7, :full, true, 0.0, 0.0, NaN)
    A, b, beta = EffB.unpack(z, cfg, tb)
    c = vec(sum(A, dims=2))
    gap = minimum(abs(c[i] - c[j]) for i in 1:s-1 for j in i+1:s)
    mx = max(maximum(abs, A), maximum(abs, b))
    mi = max(maximum(abs ∘ imag, A), maximum(abs ∘ imag, b))
    @printf(out, "cand %d [%s] %s hist %s | gap %.3e maxAb %.3e maxIm %.3e c2 %s secs %.0f\n", nc, hdr, cls,
        join([@sprintf("%.1e", Float64(h)) for h in hist], " "), Float64(gap), Float64(mx), Float64(mi),
        @sprintf("%.4e%+.4ei", Float64(real(c[2])), Float64(imag(c[2]))), time() - t1)
    flush(out)
    if cls == "genuine"
        open(fn * ".$(nc).txt", "w") do io
            println(io, "# explicit RK, s = $s stages, effective order 7 ($(cplx ? "complex" : "real") coefficients), check B seff7_search_b")
            println(io, "# source: refine.jl (256 bits) of candidate $nc in $(basename(fn)) [$hdr]")
            @printf(io, "# max gamma(t)|(alpha.beta)(t) - (beta.e)(t)| over |t| <= 7: %.3e\n", Float64(hist[end]))
            println(io, "# convention: alpha first then beta = beta first then exact flow; beta(.) = 0; trees as nested parentheses")
            for i in 2:s, j in 1:i-1
                println(io, "a $i $j ", cplx ? "$(real(A[i,j])) $(imag(A[i,j]))" : "$(real(A[i,j]))")
            end
            for i in 1:s
                println(io, "b $i ", cplx ? "$(real(b[i])) $(imag(b[i]))" : "$(real(b[i]))")
            end
            for k in tb.betaidx
                println(io, "beta $(tb.names[k]) ", cplx ? "$(real(beta[k])) $(imag(beta[k]))" : "$(real(beta[k]))")
            end
        end
    end
end
close(out)
