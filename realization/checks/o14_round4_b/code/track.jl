# Numerical Puiseux check at w = 0 (checker B): the 40 moving sheets are computed exactly at w = 1/100
# (Groebner basis over QQ, certified roots, see smallw.jl), then followed along real w -> 0 by a
# high-order Taylor predictor (series solution of the bilinear system, order NT) and a Newton corrector,
# in the chart h(f) = h(g) = 1.  At target nodes the points are refined at high precision and the
# normalized cuts Q~, I_L~, I_R~ and their logarithmic derivatives w v'/v along each sheet are computed.
# As w -> 0, w v'/v tends to the order of v on that sheet (w-units).
# Usage: julia track.jl tprec cutprec outprefix targets...   (targets as exponents k: w = 10^-k)
using Nemo, Groebner, LinearAlgebra
include(joinpath(@__DIR__, "defs.jl"))
include(joinpath(@__DIR__, "smallw_lib.jl"))   # exact_fibre, staircase, CF, HVEC, YVEC

const CB = Complex{BigFloat}

# chart system pieces
function Cmat(w)  # 8 matrices (A0 + w A1) as CB
    [CB.(A0) .+ w .* CB.(A1) for (A0, A1) in CF]
end
const A1s = [CB.(A1) for (A0, A1) in CF]

function jac(Cw, f, g)
    J = zeros(CB, 10, 10)
    for k in 1:8
        J[k, 1:5] = Cw[k] * g          # d/df_i = sum_j C[i,j] g_j
        J[k, 6:10] = transpose(Cw[k]) * f
    end
    J[9, 1:5] = CB.(HVEC); J[10, 6:10] = CB.(HVEC)
    J
end
resid(Cw, f, g) = vcat([transpose(f) * Cw[k] * g for k in 1:8], [sum(HVEC .* f) - 1, sum(HVEC .* g) - 1])

# Taylor coefficients of the sheet through (f0,g0) at w0, in powers of D = w - w0
function taylor(w0, f0, g0, N)
    Cw = Cmat(w0)
    F = lu(jac(Cw, f0, g0))
    fs = [f0]; gs = [g0]
    for n in 1:N
        rhs = zeros(CB, 10)
        for k in 1:8
            s = zero(CB)
            for a in 1:(n - 1)
                s += transpose(fs[a + 1]) * Cw[k] * gs[n - a + 1]
            end
            for a in 0:(n - 1)
                s += transpose(fs[a + 1]) * A1s[k] * gs[n - 1 - a + 1]
            end
            rhs[k] = -s
        end
        c = F \ rhs
        push!(fs, c[1:5]); push!(gs, c[6:10])
    end
    fs, gs
end

function newton(w, f, g; iters = 8)
    Cw = Cmat(w); corr = BigFloat(Inf)
    for it in 1:iters
        J = jac(Cw, f, g); r = resid(Cw, f, g)
        d = J \ r
        f = f - d[1:5]; g = g - d[6:10]
        corr = maximum(abs.(d))
        corr < BigFloat(2)^(-precision(BigFloat) + 20) && break
    end
    f, g, corr
end

function main()
    tprec = parse(Int, ARGS[1]); cutprec = parse(Int, ARGS[2]); outp = ARGS[3]
    targets = parse.(Int, ARGS[4:end])
    # --- exact start at w = 1/100
    w0q = QQ(1, 100)
    m, coords = exact_fibre(w0q)
    pb = maximum(maximum(nbits(numerator(coeff(q, i))) + nbits(denominator(coeff(q, i))) for i in 0:degree(q)) for q in coords)
    prec0 = round(Int, 1.3 * pb) + 20000
    pts = start_points(m, coords, prec0)     # 40 vectors of 10 AcbFieldElem (f1..f5,g1..g5) in chart f1=g1=1
    setprecision(BigFloat, tprec)
    sheets = Vector{Tuple{Vector{CB},Vector{CB}}}()
    for c in pts
        v = [CB(BigFloat(midpoint(real(x))), BigFloat(midpoint(imag(x)))) for x in c]
        f = v[1:5]; g = v[6:10]
        f = f ./ sum(HVEC .* f); g = g ./ sum(HVEC .* g)
        f, g, _ = newton(CB(1 // 100), f, g)
        push!(sheets, (f, g))
    end
    println("start: 40 sheets at w=1/100, min pairwise distance ",
            Float64(minimum(maximum(abs.(vcat(sheets[i]...) - vcat(sheets[j]...))) for i in 1:40 for j in (i + 1):40)))
    flush(stdout)
    # --- tracking
    NT = 30
    # path: arc from 1/100 to e^{i phi}/100, then the ray arg w = phi towards 0 (avoids real branch points)
    phi = BigFloat(get(ENV, "PHI", "0.7"))
    r = BigFloat(1) / 100; th = BigFloat(0)
    nsteps = 0; worstall = -Inf
    function step!(sheets, wc, wn)
        ser = [taylor(wc, sheets[s][1], sheets[s][2], NT) for s in 1:40]
        newsheets = similar(sheets); worst = -Inf
        for s in 1:40
            fs, gs = ser[s]
            D = wn - wc
            fp = sum(fs[n + 1] * D^n for n in 0:NT); gp = sum(gs[n + 1] * D^n for n in 0:NT)
            fn, gn, _ = newton(wn, fp, gp)
            pc = maximum(abs.(vcat(fn - fp, gn - gp)))
            newsheets[s] = (fn, gn)
            worst = max(worst, Float64(log10(pc + BigFloat(10)^(-(tprec * 3) ÷ 10))))
        end
        dmin = minimum(maximum(abs.(vcat(newsheets[i]...) - vcat(newsheets[j]...))) for i in 1:40 for j in (i + 1):40)
        worst < Float64(log10(dmin)) - 8 || error("unsafe step at w=$(ComplexF64(wc)): log10 predictor error $worst, log10 min separation $(Float64(log10(dmin)))")
        newsheets, worst - Float64(log10(dmin))
    end
    function radius_est(wc, sheets)
        rho = BigFloat(Inf)
        for s in 1:40
            fs, gs = taylor(wc, sheets[s][1], sheets[s][2], NT)
            for n in (NT - 9):NT
                cn = maximum(abs.(vcat(fs[n + 1], gs[n + 1])))
                cn > 0 && (rho = min(rho, cn^(-BigFloat(1) / n)))
            end
        end
        rho
    end
    wpt(r, th) = CB(r * cos(th), r * sin(th))
    while th < phi
        wc = wpt(r, th)
        L = min(r / 4, radius_est(wc, sheets) / 4)
        thn = min(th + L / r, phi)
        sheets, q = step!(sheets, wc, wpt(r, thn)); worstall = max(worstall, q); nsteps += 1
        th = thn
    end
    println("arc done in $nsteps steps"); flush(stdout)
    for tk in sort(targets)
        rt = BigFloat(10)^(-tk)
        while r > rt
            wc = wpt(r, phi)
            L = min(r / 4, radius_est(wc, sheets) / 4)
            rn = max(r - L, rt)
            sheets, q = step!(sheets, wc, wpt(rn, phi)); worstall = max(worstall, q); nsteps += 1
            r = rn
        end
        dmin = minimum(maximum(abs.(vcat(sheets[i]...) - vcat(sheets[j]...))) for i in 1:40 for j in (i + 1):40)
        println("reached |w|=1e-$tk (arg $(Float64(phi))); steps $nsteps; worst log10(predictor error/min separation) $worstall; log10 min separation ", Float64(log10(dmin))); flush(stdout)
        evaluate_at(tk, sheets, cutprec, outp, phi)
        setprecision(BigFloat, tprec)
    end
end

function evaluate_at(tk, sheets, cutprec, outp, phi)
    open("$(outp)_1e-$(tk).txt", "w") do fh
        println(fh, "# w=1e-$tk cutprec=$cutprec; k, f(h-normalized, 8 digits), g, log10|Q~|, log10|I_L~|, log10|I_R~|, Re w v'/v for Q~, I_L~, I_R~, max |Im|, log10 Newton residual")
        for (s, (f0, g0)) in enumerate(sheets)
            setprecision(BigFloat, cutprec) do
                w = CB(BigFloat(10)^(-tk) * cos(BigFloat(phi)), BigFloat(10)^(-tk) * sin(BigFloat(phi)))
                f = CB.(f0); g = CB.(g0)
                f, g, corr = newton(w, f, g; iters = 30)
                fs, gs = taylor(w, f, g, 1)
                delta = BigFloat(2)^(-300)
                v0 = cuts(f, g, w)
                v1 = cuts(f + w * delta * fs[2], g + w * delta * gs[2], w * (1 + delta))
                ld = [(v1[i] - v0[i]) / (delta * v0[i]) for i in 1:3]
                fstr = [string(round(ComplexF64(x); sigdigits = 8)) for x in f]
                gstr = [string(round(ComplexF64(x); sigdigits = 8)) for x in g]
                lg = [string(Float64(log10(abs(x)))) for x in v0]
                lds = [string(round(Float64(real(x)); digits = 6)) for x in ld]
                println(fh, join([string(s); fstr; gstr; lg; lds; string(Float64(maximum(abs.(imag.(ld))))); string(Float64(log10(corr + BigFloat(10)^(-cutprec))))], "\t"))
                flush(fh)
            end
        end
    end
end

convq(x) = CB(BigFloat(numerator(x)) / BigFloat(denominator(x)))
function det_piv(A)
    A = copy(A); n = size(A, 1); d = one(A[1, 1])
    for c in 1:n
        piv = c + argmax([abs(A[r, c]) for r in c:n]) - 1
        if piv != c
            A[[c, piv], :] = A[[piv, c], :]; d = -d
        end
        d *= A[c, c]
        iszero(A[c, c]) && return d
        for r in (c + 1):n
            fct = A[r, c] / A[c, c]
            for k in c:n; A[r, k] -= fct * A[c, k]; end
        end
    end
    d
end
function cuts(f, g, w)
    hf = sum(HVEC .* f); hg = sum(HVEC .* g)
    Q, _ = quartic_cut(f, g, w, convq)
    RL = prefix_parts(moments(g, 1 - w, convq), convq, det_piv)
    RR = prefix_parts(moments(f, w, convq), convq, det_piv)
    IL = RL[1] / (RL[2]^3 * RL[3]^15); IR = RR[1] / (RR[2]^3 * RR[3]^15)
    [Q / (hf^2 * hg^4), IL / hg^69, IR / hf^69]
end

main()
