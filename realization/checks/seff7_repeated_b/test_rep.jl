# Tests of rep.jl / rsearch.jl / rrefine.jl (check B of seff7_repeated).
# usage: julia test_rep.jl METHODFILE...   (stored repeated-node (8, 7) methods of the note, layout a/b/beta;
#        complex files: two numbers re im per entry). Pair (i, j) read from the file's first line "c_i = c_j".
# read_method / parse_bracket follow ../seff7_search_b/test_effb.jl.
include(joinpath(@__DIR__, "rep.jl"))
setprecision(BigFloat, 256)
tb = EffB.build_tables(7)

# 1. fast Jacobian against ForwardDiff of the plain residual, hinge rows active
rng = MersenneTwister(7)
for (s, mode, pi, pj) in [(7, :d1, 2, 3), (7, :full, 4, 7), (8, :d1, 2, 3), (8, :full, 4, 8), (7, :full, 3, 4)]
    cfg = EffB.Cfg(s, 7, mode, false, 0.3, 0.6, NaN)
    fj, n = make_fast_rep(cfg, tb, pi, pj)
    f = make_plain_rep(cfg, tb, pi, pj)
    x = make_start_rep(rng, cfg, tb, pi, pj)
    x .+= 0.01 .* randn(rng, n)
    r, J = fj(x)
    J2 = ForwardDiff.jacobian(f, x)
    nh = sum(abs.(r[length(tb.names)+2:end]) .> 0)
    A, b, _ = EffB.unpack(x, cfg, tb)
    c = vec(sum(A, dims=2))
    x0 = make_start_rep(rng, cfg, tb, pi, pj)
    A0, _, _ = EffB.unpack(x0, cfg, tb); c0 = vec(sum(A0, dims=2))
    @printf("J test s=%d %s rep(%d,%d): |r - r_plain| %.1e  |J - J_FD| %.1e (|J| %.1e), active hinge rows %d, start |c_i - c_j| %.1e, row %d = %.3e vs c diff %.3e\n",
        s, mode, pi, pj, maximum(abs, r - f(x)), maximum(abs, J - J2), maximum(abs, J), nh, abs(c0[pi] - c0[pj]),
        length(tb.names) + 1, r[length(tb.names)+1], c[pi] - c[pj])
end

function parse_bracket(str)
    par = Int[]; stack = Int[]
    for ch in str
        if ch == '['
            push!(par, isempty(stack) ? 0 : stack[end]); push!(stack, length(par))
        elseif ch == ']'
            pop!(stack)
        end
    end
    return EffB.canon(par, 1)
end

function read_method(fn)
    A = Dict{Tuple{Int,Int},Complex{BigFloat}}(); b = Dict{Int,Complex{BigFloat}}(); beta = Dict{String,Complex{BigFloat}}()
    num(w, k) = length(w) > k ? complex(parse(BigFloat, w[k]), parse(BigFloat, w[k+1])) : complex(parse(BigFloat, w[k]))
    for ln in eachline(fn)
        startswith(ln, "#") && continue
        w = split(ln)
        isempty(w) && continue
        if w[1] == "a"
            A[(parse(Int, w[2]), parse(Int, w[3]))] = num(w, 4)
        elseif w[1] == "b"
            b[parse(Int, w[2])] = num(w, 3)
        elseif w[1] == "beta"
            beta[parse_bracket(w[2])] = num(w, 3)
        end
    end
    s = maximum(keys(b))
    Am = zeros(Complex{BigFloat}, s, s)
    for ((i, j), v) in A
        Am[i, j] = v
    end
    bt = zeros(Complex{BigFloat}, length(tb.names))
    for (k, v) in beta
        bt[tb.idx[k]] = v
    end
    return Am, [b[i] for i in 1:s], bt
end

# 2. the note's stored methods: residual, gaps, rd, sd, D(1), classical order with own code; Float64 residual of
#    rsearch.jl's function at the rounded method (full and d1); refinement from a perturbed copy (real files)
for fn in ARGS
    m = match(r"c_(\d) = c_(\d)", readline(fn))
    pi, pj = parse(Int, m[1]), parse(Int, m[2])
    A, b, beta = read_method(fn)
    s = length(b)
    cplx = maximum(abs ∘ imag, vcat(vec(A), b)) > 0
    d = diag_rep(A, b, beta, tb, pi, pj)
    @printf("%s: s %d pair (%d,%d) complex %s | res %.2e |c_i-c_j| %.1e other gap %.3e (%d,%d) rd %.4e sd %.4e D(1) %.1e clo %d max|A,b| %.3e\n",
        basename(fn), s, pi, pj, cplx, Float64(d.res), Float64(d.con), Float64(d.gapo), d.pr..., Float64(d.rd), Float64(d.sd),
        Float64(d.d1), d.clo, Float64(d.mx))
    cplx && continue
    Ar, br, betar = real.(A), real.(b), real.(beta)
    # negative control: a_32 changed by 1e-8
    A2 = copy(Ar); A2[3, 2] += big"1e-8"
    @printf("   negative control (a_32 + 1e-8): res %.2e\n", Float64(diag_rep(A2, br, betar, tb, pi, pj).res))
    z = EffB.full_from(Ar, br, betar, tb)
    for mode in (:full, :d1)
        (mode == :d1 && pj == s) && continue
        cfg = EffB.Cfg(s, 7, mode, false, 1e-3, 100.0, NaN)
        fj, n = make_fast_rep(cfg, tb, pi, pj)
        if mode == :full
            x = Float64.(z)
        else
            x = Float64[]
            for i in 2:s, k in 1:i-1
                (i == s && k == 1) && continue
                push!(x, Float64(Ar[i, k]))
            end
            append!(x, Float64.(betar[tb.betaidx]))
        end
        r, _ = fj(x)
        @printf("   rsearch residual function, mode %s, Float64 rounding: max|r| %.2e (E rows %.2e)\n", mode,
            maximum(abs, r), maximum(abs, r[1:length(tb.names)]))
    end
    zp = z .+ big"1e-9" .* BigFloat.(randn(rng, length(z)))
    t1 = time()
    _, A3, b3, beta3, hist = refine_rep(zp, s, tb, pi, pj)
    d3 = diag_rep(A3, b3, beta3, tb, pi, pj)
    @printf("   refine_rep from perturbation 1e-9: hist %s | res %.1e con %.1e sd %.4e, distance to stored %.1e (%.0f s)\n",
        join([@sprintf("%.0e", Float64(h)) for h in hist], " "), Float64(d3.res), Float64(d3.con), Float64(d3.sd),
        Float64(maximum(abs, EffB.full_from(A3, b3, beta3, tb) .- z)), time() - t1)
end
