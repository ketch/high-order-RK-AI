# julia contk.jl WORD in.jsonl line marksfile2 K2 seed out.jsonl seconds: a zero of redk.jl (redq.jl) (second part) is moved to other marks and, if K2 has one mark more, to a larger K with the same I.
# The additional mark m comes from infinity: rho = a/m goes from 1e-7 to its value (the factor t - m of the weight, scaled). Residuals in double-double, least-norm Newton steps; when the step length gets small, random moves inside the solution set that improve the condition.
# The order in which the old marks go to the new ones is chosen at random for every path.
ENV["FORM"] = "fit"; include("redq.jl"); include("dd.jl")
const wd = ARGS[1]; const l0 = readlines(ARGS[2])[parse(Int, ARGS[3])]; arr(k) = parse.(Float64, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l0)[1], ",")); const v0 = arr("v"); const mk0 = arr("mk"); const op = parse(Int, match(r"\"op\":(\d+)", l0)[1]); const K1 = parse(Int, match(r"\"K\":(\d+)", l0)[1])
const K2 = parse(Int, ARGS[5]); const MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K2 ")]; const rng = MersenneTwister(parse(Int, ARGS[6])); const lim = parse(Float64, ARGS[8]); BLAS.set_num_threads(1)
const HMIN = parse(Float64, get(ENV, "HMIN", "2e-5")); const NMV = parse(Int, get(ENV, "NMV", "600")); const n1 = length(mk0); const n2 = length(MK[1]); n2-n1 in (0, 1) && K2-n2 == K1-n1 || error("I differs")
const P0 = RK(Float64, op, wd, K2, MK[1]); const NI = groups(P0; ind=true)[end]; const Q0 = RK(DD, op, wd, K2, DD.(MK[1]))
"scaled marks at the parameter t; z0, z1: the marks as values 1/m for the last one"
function path(t, M0, M1, r1); m = (1-t) .* M0 .+ t .* M1; r1 === nothing ? m : [m; 1/((1-t)*1e-7*sign(r1)+t*r1)]; end
function fg(mk); P = withmk(P0, mk); Q = withmk(Q0, DD.(mk)); QF(P, groups(P)[end]), ddres(z -> eqs(Q, z)); end
function jac(f, v); w = max.(.2, abs.(v)); M = jaco(f, v)*Diagonal(w); sc = Diagonal(ones(size(M, 1))); svd(sc*M; full=true), w, sc; end
"Newton steps of least norm; nothing if they do not converge fast"
function newton(f, g, v; tol=1e-8)
    m0 = Inf; for k in 1:10; r = safe(g, v); r === nothing && return nothing; F, w, sc = jac(f, v); s = -(F.V[:, 1:NI]*((F.U[:, 1:NI]'*(sc*r)) ./ F.S[1:NI])); m = maximum(abs, s); (m > .3 || (k > 1 && m > .5m0)) && return nothing; m0 = m; v = v .+ w .* s; m < tol && return v; end; nothing
end
function qual(f, v); F, w, _ = jac(f, v); log10(F.S[NI]/F.S[1]) - 2log10(max(3, maximum(abs, v))), F, w; end
"random moves inside the solution set that improve (or nearly keep) the condition"
function better(f, g, v, n)
    q0, F, w = qual(f, v); m = NI; st = .1; for _ in 1:n; N = F.V[:, m+1:end]; d = N*randn(rng, size(N, 2)); u = try; newton(f, g, v .+ (st*rand(rng)/maximum(abs, d)) .* w .* d); catch x; x isa ERRS ? nothing : rethrow(); end; u === nothing && (st *= .7; continue); q1, F1, w1 = qual(f, u); if q1 > q0-.01; v, q0, F, w = u, q1, F1, w1; st = min(1.3st, .3); else; st *= .85; end; end; v
end
function main()
    t0 = time(); np = 0; best = Float64[]
    while time()-t0 < lim
        np += 1; M2 = rand(rng, MK); full = [1.0; M2]; pm = randperm(rng, n2+1); np == 1 && (pm = sortperm(full)); s = full[pm] ; old = [1.0; mk0]                                   # old scale mark -> s[1]
        if np == 1; o = sortperm(sortperm(old)); k = n2 > n1 ? length(full) : 0; r = [q for q in 1:n2+1 if q != k]; s = [s[r[o]]; n2 > n1 ? s[k] : Float64[]]; end
        tgt = s[2:end] ./ s[1]; r1 = n2 > n1 ? 1/tgt[end] : nothing; M1 = tgt[1:n1]; v = copy(v0); t = 0.0; h = .02; nst = 0; nmv = 0; f, g = fg(path(0.0, mk0, M1, r1)); u = newton(f, g, v); u === nothing && (u = lmd(f, g, v; it=50)[1]; norm(g(u)) < 1e-6 || (println("start fails ", norm(g(v)), " ", norm(g(u))); continue)); v = u; v = better(f, g, v, 100)
        while t < 1 && time()-t0 < lim && nmv < NMV
            t1 = min(1.0, t+h); f1, g1 = fg(path(t1, mk0, M1, r1)); u = try; newton(f1, g1, v); catch x; x isa ERRS ? nothing : rethrow(); end; nst += 1
            if u !== nothing; v = u; t = t1; h = min(1.6h, .1); f, g = f1, g1; continue; end
            h /= 2; h > HMIN && continue
            h = 8HMIN; nmv += 12; v = better(f, g, v, 12)
        end
        push!(best, t); F, w, _ = jac(f, v); @printf("path %d: t %.4f, %d steps, %d moves, marks %s, sv %.0e %.0e, max|v| %.1f, %.0f s\n", np, t, nst, nmv, round.(tgt, digits=3), F.S[1], F.S[NI], maximum(abs, v), time()-t0); flush(stdout)
        if t == 1                      # back to the scale and the order of the marks file: full = s up to the order; a belongs to s[1]
            v[2] *= 1/s[1]; P = withmk(P0, M2); Q = withmk(Q0, DD.(M2)); g = ddres(z -> eqs(Q, z)); D = eqs(P, v; detail=true); ev = enodes(P, D); println("  REACHED, residual ", norm(g(v)), " d ", D.d, " a ", D.m[1], " x ", round.(D.x, digits=4), " sizes ", D.sizes, " special nodes ", round.(ev, digits=4)); flush(stdout)
            maximum(abs.(imag.(ev)); init=0.0) == 0 && open(ARGS[7], "a") do q; println(q, "{\"op\":$op,\"w\":\"$wd\",\"e\":$(P.e),\"K\":$K2,\"I\":$(P.p.I),\"mk\":$M2,\"RR\":\"$RR\",\"v\":$v}"); end
        end
    end
    println("end: $np paths, t ", sort(best; rev=true)[1:min(end, 10)])
end
main()
