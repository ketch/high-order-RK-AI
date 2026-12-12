# refrep.jl: BigFloat refinement of eo7r.jl candidates with the repeated node c_i = c_j kept exactly (substitution
# a_j1 = c_i - sum_{k>=2} a_jk, mode full: all other a_kl and b free, no D(1), no hinge rows), so a converged point is an
# exact zero of the full effective-order system with c_i = c_j. Damped Gauss-Newton (mu = ||r||^2) as refine_b.jl.
# Real or complex (unknowns split into real and imaginary parts; bilinear residual).
# Usage: julia refrep.jl tabs.json i,j file.sol|file.ref cplx(0|1) [bits=256] [steps=30] [maxlines=1000]
# Output (stdout): one line per candidate: residual history, quadratic flag, diagnostics. Genuine points
# (last residual < 1e-60) are written to file.lineN.rref (layout a i j value / b i value / beta tree value; complex:
# a i j re im).
include(joinpath(@__DIR__, "eo7r.jl"))
using Printf

function readref(fn, s)
    A = zeros(BigFloat, s, s); b = zeros(BigFloat, s); be = BigFloat[]
    for l in eachline(fn)
        (startswith(l, "#") || isempty(strip(l))) && continue
        w = split(l)
        if w[1] == "a"
            A[parse(Int, w[2]), parse(Int, w[3])] = parse(BigFloat, w[4])
        elseif w[1] == "b"
            b[parse(Int, w[2])] = parse(BigFloat, w[3])
        elseif w[1] == "beta"
            push!(be, parse(BigFloat, w[3]))
        end
    end
    A, b, be
end

function quadflag(h)
    # check A's criterion: some step with r_(k-1) < 1e-10 and log10 r_k <= 1.5 log10 r_(k-1)
    any(k -> h[k-1] < 1e-10 && h[k] > 0 && log10(h[k]) <= 1.5 * log10(h[k-1]), 2:length(h)) ||
        (length(h) >= 2 && h[end] == 0)
end

function refmain()
    Tb = load(ARGS[1]); s = Tb.s
    ri, rj = parse.(Int, split(ARGS[2], ","))
    fn = ARGS[3]; cplx = ARGS[4] == "1"
    bits = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 256
    nsteps = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 30
    maxl = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 1000
    setprecision(BigFloat, bits)
    cfg = Cfg(mode = :full, ri = ri, rj = rj)
    nA = s * (s - 1) ÷ 2; nbe = length(Tb.btrees); nE = length(Tb.tm)
    pts = Any[]
    if endswith(fn, ".ref") || endswith(fn, ".rref")
        A, b, be = readref(fn, s); push!(pts, (1, complex.(A), complex.(b), complex.(be)))
    else
        for (li, l) in enumerate(readlines(fn))
            (startswith(l, "#") || isempty(strip(l))) && continue
            v = [parse(BigFloat, x) for x in split(l)]
            if cplx
                h = length(v) ÷ 2; v = complex.(v[1:h], v[h+1:end])
            else
                v = complex.(v)
            end
            A = zeros(Complex{BigFloat}, s, s); kk = 0
            for i in 2:s, j in 1:i-1
                kk += 1; A[i, j] = v[kk]
            end
            push!(pts, (li, A, v[nA+1:nA+s], v[nA+s+1:nA+s+nbe]))
            length(pts) >= maxl && break
        end
    end
    for (li, A0, b0, be0) in pts
        zAb = zfromtab(A0, b0, s, cfg)        # drops a_j1 (recomputed from c_i)
        z = vcat(zAb, be0)
        nz = length(z)
        g! = if cplx
            (r, w) -> begin
                zz = complex.(w[1:nz], w[nz+1:end]); rc = zeros(eltype(zz), nE)
                resid!(rc, zz, Tb, cfg); r[1:nE] .= real.(rc); r[nE+1:end] .= imag.(rc); r
            end
        else
            (r, w) -> resid!(r, w, Tb, cfg)
        end
        w = cplx ? vcat(real.(z), imag.(z)) : real.(z)
        nrr = cplx ? 2nE : nE
        r = zeros(BigFloat, nrr); hist = Float64[]
        for it in 1:nsteps
            g!(r, w); push!(hist, Float64(maximum(abs, r)))
            hist[end] < 1e-60 && break
            J = ForwardDiff.jacobian(g!, zeros(BigFloat, nrr), w)
            w = w - (J' * J + sum(abs2, r) * I) \ (J' * r)
        end
        zz = cplx ? complex.(w[1:nz], w[nz+1:end]) : w
        A, b, nAb = tableau(zz, s, cfg)
        c = vec(sum(A, dims = 2))
        gap = minimum(Float64(abs(c[i] - c[j])) for i in 2:s for j in 1:i-1 if !(j == ri && i == rj))
        rd, sd, rgap = repdiag(A, Tb, ri, rj)
        mAb = Float64(max(maximum(abs, A), maximum(abs, b)))
        imAb = Float64(max(maximum(abs ∘ imag, A), maximum(abs ∘ imag, b)))
        d1 = Float64(maximum(abs, transpose(b) * (A + Diagonal(c) - I)))
        ok = hist[end] < 1e-60
        @printf("line %d: residual history %s | genuine %d quad %d gap_other %.3e rgap %.1e rd %.3e sd %.3e maxAb %.3e imAb %.3e D1 %.1e c %s\n",
                li, join([@sprintf("%.1e", h) for h in hist], " "), ok, quadflag(hist), gap, rgap, rd, sd, mAb, imAb, d1,
                join([cplx ? @sprintf("%.4f%+.4fi", Float64(real(x)), Float64(imag(x))) : @sprintf("%.6f", Float64(x)) for x in c], " "))
        flush(stdout)
        if ok
            tn = JSON.parsefile(ARGS[1])["trees"]
            br(x) = replace(x, "(" => "[", ")" => "]", "," => "", " " => "")
            open(fn * ".line$(li).rref", "w") do io
                println(io, "# explicit RK, s = $s stages, effective order $(Tb.p), repeated node c_$ri = c_$rj imposed exactly ($(cplx ? "complex" : "real"))")
                println(io, "# refined by refrep.jl ($(bits) bits) from $(basename(fn)) line $li")
                println(io, "# max |gamma(t) * ((alpha*beta)(t) - (beta*e)(t))| over |t| <= $(Tb.p): ", @sprintf("%.3e", hist[end]))
                println(io, "# rows differ by rd = ", @sprintf("%.3e", rd), "; stage B-series difference (order <= $(Tb.p - 1)) sd = ", @sprintf("%.3e", sd))
                println(io, "# convention: alpha then beta equals beta then exact flow; beta([]) = 0, beta = 0 on order-$(Tb.p) trees")
                fmt(x) = cplx ? string(real(x)) * " " * string(imag(x)) : string(x)
                for i in 2:s, j in 1:i-1
                    println(io, "a $i $j ", fmt(A[i, j]))
                end
                for i in 1:s
                    println(io, "b $i ", fmt(b[i]))
                end
                for (k, t) in enumerate(Tb.btrees)
                    println(io, "beta ", br(tn[t]), " ", fmt(zz[nAb+k]))
                end
            end
        end
    end
end
refmain()
