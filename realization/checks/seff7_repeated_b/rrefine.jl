# Refine candidates of rsearch.jl in 256-bit arithmetic with c_pi = c_pj as a residual row (rep.jl refine_rep).
# Classification (as ../seff7_search_b/classify_b.py): genuine = below 1e-60 at most 5 steps after the first value
# below 1e-15 (the best iterate is kept); slow = below 1e-15 but not genuine; spurious otherwise.
# usage: julia rrefine.jl s pi pj FILE.sol [maxcands] -> FILE.sol.rref (one line per candidate) and
#        FILE.sol.N.txt for each genuine method (layout a i j / b i / beta TREE).
include(joinpath(@__DIR__, "rep.jl"))
setprecision(BigFloat, 256)
s = parse(Int, ARGS[1]); pi_ = parse(Int, ARGS[2]); pj = parse(Int, ARGS[3]); fn = ARGS[4]
maxc = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : typemax(Int)
tb = EffB.build_tables(7)
out = open(fn * ".rref", "w")
hdr = ""
nc = 0
for ln in eachline(fn)
    if startswith(ln, "#")
        global hdr = ln[3:end]; continue
    end
    global nc += 1
    nc > maxc && break
    z0 = parse.(BigFloat, split(ln))
    t1 = time()
    x, A, b, beta, hist = try
        refine_rep(z0, s, tb, pi_, pj)
    catch err
        @printf(out, "cand %d [%s] error %s\n", nc, hdr, sprint(showerror, err)[1:min(end, 200)]); flush(out)
        continue
    end
    i15 = findfirst(<(big"1e-15"), hist)
    i60 = findfirst(<(big"1e-60"), hist)
    fast = i15 !== nothing && i60 !== nothing && i60 - i15 <= 5
    cls = fast ? "genuine" : (minimum(hist) < big"1e-15" ? "slow" : "spurious")
    d = diag_rep(A, b, beta, tb, pi_, pj)
    @printf(out, "cand %d [%s] %s hist %s | res %.2e con %.2e gapo %.3e pair %d %d rd %.3e sd %.3e d1 %.2e clo %d maxAb %.3e secs %.0f | c %s\n",
        nc, hdr, cls, join([@sprintf("%.1e", Float64(h)) for h in hist], " "), Float64(d.res), Float64(d.con),
        Float64(d.gapo), d.pr[1], d.pr[2], Float64(d.rd), Float64(d.sd), Float64(d.d1), d.clo, Float64(d.mx),
        time() - t1, join([@sprintf("%.5f", Float64(v)) for v in d.c], " "))
    flush(out)
    if cls == "genuine"
        open(fn * ".$(nc).txt", "w") do io
            println(io, "# explicit RK, s = $s stages, effective order 7 (real), c_$(pi_) = c_$(pj) imposed; check B of seff7_repeated")
            println(io, "# source: rrefine.jl (256 bits) of candidate $nc in $(basename(fn)) [$hdr]")
            @printf(io, "# max gamma(t)|(alpha.beta)(t) - (beta.e)(t)| over |t| <= 7: %.3e; |c_%d - c_%d| = %.1e\n",
                Float64(d.res), pi_, pj, Float64(d.con))
            @printf(io, "# rd %.3e sd %.3e other gap %.3e D(1) defect %.2e classical order %d max|A,b| %.3e\n",
                Float64(d.rd), Float64(d.sd), Float64(d.gapo), Float64(d.d1), d.clo, Float64(d.mx))
            println(io, "# convention: alpha first then beta = beta first then exact flow; beta(.) = 0; trees as nested parentheses")
            for i in 2:s, j in 1:i-1
                println(io, "a $i $j ", A[i, j])
            end
            for i in 1:s
                println(io, "b $i ", b[i])
            end
            for k in tb.betaidx
                println(io, "beta $(tb.names[k]) ", beta[k])
            end
        end
    end
end
close(out)
