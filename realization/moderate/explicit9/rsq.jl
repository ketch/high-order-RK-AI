# julia rsq.jl WORD openings|all K marksfile seed out.jsonl seconds: zeros of redq.jl, residuals in double-double
# Levenberg-Marquardt (lmd) with the equations FORM=proj|tls|fit of redq.jl; the output is for hpl.jl. SOL, LMIN are not used here
# GR: numbers of the groups at which an iteration ends (chain; n; W_(m-2); ..; W_2; psi_1 J J; psi_0 J), e.g. 2,6; default: the last one only (all equations at once). TRY: further tries of a group from other points of the solution set of the earlier ones; STEP: length of these moves
# NZ: stop after NZ zeros; LMIN: least damping factor; JDD=1: derivatives in double-double. RR: see game.jl; NOR=0: equations without division by the size of the functionals. The output is for hpl.jl (same RR)
include("redq.jl"); include("dd.jl")
struct FG; f; g; ni::Int; end                      # ni: number of independent equations
const JDD = get(ENV, "JDD", "0") == "1"
const PAT = parse(Int, get(ENV, "PAT", "12")); const R1 = parse(Float64, get(ENV, "R1", "1e-4")); const PAT2 = parse(Int, get(ENV, "PAT2", "60"))      # points below R1 are iterated with the patience PAT2
fgn(P, Q, n, ni) = FG(JDD ? QF(Q, n) : get(ENV, "CDD", "0") == "1" ? QF{Float64}(P, n, Q) : QF(P, n), ddres(z -> eqs(Q, z)[1:n]), ni)
function solve1(h, u; it=300, pat=PAT, la=1e-2); z, r = lmd(h.f, h.g, u; it=it, pat=pat, la=la, tol=1e-12); 1e-11 < r < R1 && pat == PAT && ((z, r) = lmd(h.f, h.g, z; it=600, pat=PAT2, tol=1e-12)); z, r, r < 1e-10 && maximum(abs, z) < 30 ? :ok : :lm; end
function move(h, v, st, rng); for _ in 1:6; w = max.(.2, abs.(v)); M = jaco(h.f, v)*Diagonal(w); V = svd(M; full=true).V[:, h.ni+1:end]; s = V*randn(rng, size(V, 2)); u, r, y = solve1(h, v .+ st .* w .* s ./ maximum(abs, s); it=30, pat=5, la=1e-4); y == :ok && return u; st /= 2; end; v; end
function main()
    wd = ARGS[1]; e = layout(wd)[1]; ops = ARGS[2] == "all" ? collect(1:6) : parse.(Int, split(ARGS[2], ",")); K = parse(Int, ARGS[3]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")]; sd = parse(Int, ARGS[5]); out = ARGS[6]; lim = parse(Float64, ARGS[7]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    en(a, b) = parse(Float64, get(ENV, a, b)); TRY = Int(en("TRY", "1")); STEP = en("STEP", ".3"); NZ = en("NZ", "1e9"); ps = [RK(Float64, o, wd, K, MK[1]) for o in ops]; qs = Dict(o => RK(DD, o, wd, K, DD.(MK[1])) for o in ops); ix = haskey(ENV, "GR") ? parse.(Int, split(ENV["GR"], ",")) : [length(groups(ps[1]))]; G = groups(ps[1])[ix]; GI = groups(ps[1]; ind=true)[ix]; nG = length(G); ok = zeros(Int, nG); tries = zeros(Int, nG); why = Dict{Symbol,Int}(); best = [Float64[] for _ in 1:nG]; nz = 0; nc = 0; t = 0; t0 = time(); tp = t0
    println("word $wd e $e K $K I $(ps[1].p.I) unknowns $(length(start(ps[1], rng))), homogeneous groups $(length(ps[1].hom)), iterations end at ", G); flush(stdout)
    while time()-t0 < lim && nz < NZ
        t += 1; P = withmk(rand(rng, ps), rand(rng, MK)); Q = withmk(qs[P.p.op], DD.(P.p.mk)); v = start(P, rng); done = true
        for j in 1:nG
            hj = fgn(P, Q, G[j], GI[j]); h0 = fgn(P, Q, G[max(j-1, 1)], GI[max(j-1, 1)]); hit = false
            for q in 1:(j == 1 ? 1 : TRY)
                u = try; q == 1 ? v : move(h0, v, STEP*rand(rng), rng); catch x; x isa ERRS ? v : rethrow(); end; tries[j] += 1; q > 1 && (v = u); z, d, y = solve1(hj, u); y == :lm && push!(best[j], d); why[y] = get(why, y, 0)+1; if y == :ok; v = z; hit = true; break; end
            end
            hit || (done = false; break); ok[j] += 1
        end
        if done
            ha = fgn(P, Q, G[end], GI[end]); bad(u) = maximum(abs.(imag.(enodes(P, eqs(P, u; detail=true)))); init=0.0); for _ in 1:200; bad(v) == 0 && break; u = try; move(ha, v, .2, rng); catch x; x isa ERRS ? v : rethrow(); end; bad(u) <= bad(v)*1.02 && (v = u); end; cx = bad(v) > 0; r = norm(ha.g(v)); D = eqs(Q, DD.(v); detail=true); sv = svdvals(jaco(ha.f, v))
            s = Float64.(D.sizes); good = !cx && minimum(s) > 1e-9 && maximum(abs, v) < 20; nz += good; nc += cx
            @printf("%s t %d op %d r %.0e sv %.0e %.0e d %.4f a %.4f x %s; %s; sizes %s; special nodes %s; %.0f s\n", good ? "zero" : cx ? "complex" : "degenerate", t, P.p.op, r, sv[1], sv[GI[end]], Float64(D.d), Float64(D.m[1]), round.(Float64.(D.x[2:end]), digits=4), join(["$a $(round(b, digits=4))" for (a, b) in zip(names(P), v) if a[1] == 'y' || a == "rho"], " "), join([@sprintf("%.0e", z) for z in s], " "), round.(enodes(P, eqs(P, v; detail=true)), digits=4), time()-t0); flush(stdout)
            good && open(out, "a") do h; println(h, "{\"op\":$(P.p.op),\"w\":\"$wd\",\"e\":$e,\"K\":$K,\"I\":$(P.p.I),\"mk\":$(P.p.mk),\"RR\":\"$RR\",\"v\":$(fillhom(P, v))}"); end
        end
        if time()-tp > 30; tp = time(); println("$t starts, groups solved $ok, tries $tries, failed $(join([isempty(b) ? "-" : @sprintf("%.0e", minimum(b)) for b in best], " ")), zeros $nz, $(round(Int, time()-t0)) s"); flush(stdout); end
    end
    println("end: $t starts, groups solved $ok, tries $tries, zeros $nz")
end
main()
