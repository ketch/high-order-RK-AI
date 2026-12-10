# popup2e.jl: popup2.jl in which an error in cplx (singular span of a block E) counts as complex nodes (rk_explicit32)
# popup.jl: popu.jl of ../explicit11 for redup.jl (words ending with p as well). INIT=file,file: points of the same word with other marks or another K (zeros or pool points with j >= JI); a new point starts with probability PI from one of them, moved by at most SI, and the first g groups (g random) are solved together
# julia pop.jl WORD opening K marksfile seed NAME seconds: zeros of redq.jl by multilevel splitting (NOTES.md, Section 2)
# The equations are solved group by group (groups of redq.jl: chain; n; W_(m-2); ..; W_2; psi_1 J J; psi_0 J). pool[j]: points that solve the groups 1..j. Again and again a point of a pool is chosen (higher groups preferred),
# moved at random inside the solution set of its groups, and the next group is tried from there. Successes are added to the next pool and are never given up. Processes with the same NAME share their points in data/NAME.pool.jsonl.
# JUMP: probability to take one more group into a try. TOP: probability to take the highest pool (otherwise a random one); TMAX: a point is given up after TMAX tries without success
# Output: data/NAME.zeros.jsonl (format of rsq.jl, for hpl.jl). Environment: FORM, RR as in redq.jl; NMOVE, STEP: number and length of the moves before a try; PAT, R1, PAT2 as in rsq.jl; NP: size of the pools; BIAS: weight of pool j+1 relative to pool j; NZ: stop after NZ zeros
include(get(ENV, "RED", "redup")*".jl"); include("dd.jl"); include("nf.jl")
struct FG; f; g; ni::Int; end
en(a, b) = parse(Float64, get(ENV, a, b)); const PAT = Int(en("PAT", "12")); const R1 = en("R1", "1e-4"); const PAT2 = Int(en("PAT2", "60")); const NMOVE = Int(en("NMOVE", "4")); const STEP = en("STEP", ".3"); const NP = Int(en("NP", "12")); const BIAS = en("BIAS", "1.5"); const NZ = en("NZ", "1e9"); const JUMP = en("JUMP", ".2"); const TMAX = en("TMAX", "40"); const TOP = en("TOP", ".6")
fgn(P, Q, n, ni) = FG(QF(P, n), ddres(z -> eqs(Q, z; nmax=n)[1:n]), ni)
function solve1(h, u; it=300, pat=PAT, la=1e-2); z, r = lmd(h.f, h.g, u; it=it, pat=pat, la=la, tol=1e-12); 1e-11 < r < R1 && pat == PAT && ((z, r) = lmd(h.f, h.g, z; it=600, pat=PAT2, tol=1e-12)); z, r, r < 1e-10 && maximum(abs, z) < 30; end
"the same with a Newton path (nf.jl)"
function solve2(P, h, u); z, r, _, _ = nflow(h.f, h.g, u; nst=NST, renorm=x -> hnorm(P, x)); if r < 1e-4; z, r = lmd(h.f, h.g, z; it=50, pat=10, la=1e-8, tol=1e-12); end; z, r, r < 1e-10 && maximum(abs, z) < 30; end
const NST = Int(en("NST", "200")); const PF = en("PF", ".5")      # PF: probability of a Newton path instead of lmd
"largest imaginary part of the special nodes of the blocks E"
function cplx(P, v); 'E' in P.w || return 0.0; try; return cplx0(P, v); catch x; x isa ERRS || rethrow(); return 1.0; end; end
function cplx0(P, v); L = Any[]; lower(P, v[parts(P)[2]]; L=L); maximum(abs.(imag.(reduce(vcat, [eigvals(Float64.(eigK(P.p.c, l))) for l in L if l[1] == :eig]))); init=0.0); end
"the same with the nodes of the top level (word ending with p)"
cp2(P, v) = maximum(abs.(imag.(enodes(P, eqs(P, v; detail=true)))); init=0.0)
"tangent space, and quality of a point (condition, size of the unknowns, coinciding nodes)"
function tang(P, h, v); w = max.(.2, abs.(v)); M = jaco(h.f, v)*Diagonal(w); F = svd(M; full=true); x = [0; v[3:1+P.p.I]]; mk = (1 .- [0; v[2]; v[2] .* P.p.mk]) ./ v[1]; d1 = minimum(abs(x[i]-x[j]) for i in 2:length(x) for j in 1:i-1); d2 = minimum(abs(a-b) for a in x[2:end] for b in mk)
    F.V[:, h.ni+1:end], w, log10(F.S[h.ni]/F.S[1])+.5log10(min(1, 100d1))+.5log10(min(1, 100d2))-2log10(max(1, maximum(abs, v)/5)), F.S; end
"NMOVE random moves inside the solution set; a move that lowers the quality is accepted with a probability that falls with the loss, below -5.5"
function walk!(P, h, v, rng, st0; n=NMOVE)
    acc = 0; V, w, q, _ = tang(P, h, v); for _ in 1:n
        s = V*randn(rng, size(V, 2)); st = st0*rand(rng); z, r, ok = solve1(h, v .+ st .* w .* s ./ maximum(abs, s); it=30, pat=5, la=1e-4); ok || (st0 *= .7; continue); cplx(P, z) > 0 && continue; V1, w1, q1, _ = tang(P, h, z); (q1 > -5.5 || q1 > q+.5log10(rand(rng))) || continue; v, V, w, q = z, V1, w1, q1; acc += 1; end
    v, acc, st0
end
const PI0 = en("PI", ".7"); const SI = en("SI", ".1"); const JI = Int(en("JI", "5")); const P0 = en("P0", ".4")      # P0: probability of a new point if INIT is given
function initpts(n); V = Vector{Float64}[]; haskey(ENV, "INIT") || return V; for f in split(ENV["INIT"], ","), l in eachline(f); m = match(r"\"j\":(\d+)", l); m !== nothing && parse(Int, m[1]) < JI && continue; k = match(r"\"v\":\[([^\]]*)\]", l); k === nothing && continue; v = parse.(Float64, split(k[1], ",")); length(v) == n && push!(V, v); end; V; end
mutable struct Pt; v::Vector{Float64}; st::Float64; tries::Int; best::Float64; end
function main()
    wd = ARGS[1]; e = layout(wd)[1]; op = parse(Int, ARGS[2]); K = parse(Int, ARGS[3]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")][1]; sd = parse(Int, ARGS[5]); name = ARGS[6]; lim = parse(Float64, ARGS[7]); BLAS.set_num_threads(1); rng = MersenneTwister(sd); P = RK(Float64, op, wd, K, mk); Q = RK(DD, op, wd, K, DD.(mk))
    G = groups(P); GI = groups(P; ind=true); nG = length(G); H = [fgn(P, Q, G[j], GI[j]) for j in 1:nG]; n = length(start(P, rng)); pool = [Pt[] for _ in 1:nG-1]; tries = zeros(Int, nG, nG); ok = zeros(Int, nG, nG); sec = zeros(nG); best = fill(Inf, nG); fp = "data/$name.pool.jsonl"; fz = "data/$name.zeros.jsonl"; touch(fp); pos = 0; nz = 0; t0 = time(); tp = t0
    u0 = [let h = H[j]; k = 0; J = nothing; while J === nothing && k < 50; k += 1; v = start(P, rng); J = try jaco(h.f, v) catch x; x isa ERRS ? nothing : rethrow() end; end; [i for i in 1:n if all(iszero, J[:, i])]; end for j in 1:nG]      # unknowns that the groups 1..j do not contain
    println("word $wd e $e K $K unknowns $n, groups $G, independent $GI, not used: ", [length(a) for a in u0]); flush(stdout)
    VI = initpts(n); println("starting points from other problems: $(length(VI))"); iw = P.e-2P.m > 1 || wd[end] == 'p' ? 3 : 2; ms = zeros(2, nG, 3)
    add!(j, v, st) = (length(pool[j]) >= NP && deleteat!(pool[j], argmax([p.tries for p in pool[j]])); push!(pool[j], Pt(v, st, 0, Inf)))
    while time()-t0 < lim && nz < NZ
        for a in pool; filter!(p -> p.tries < TMAX, a); end; av = [0; [j for j in 1:nG-1 if !isempty(pool[j])]]; j = !isempty(VI) && rand(rng) < P0 ? 0 : rand(rng) < TOP ? maximum(av) : rand(rng, av); tt = time()
        p = Pt(Float64[], 0.0, 0, Inf); ini = j == 0 && !isempty(VI) && rand(rng) < PI0; if ini; v = rand(rng, VI); v = v .+ (SI*rand(rng)^2) .* max.(.2, abs.(v)) .* randn(rng, n); elseif j == 0; v = start(P, rng); for _ in 1:40; (try cplx(P, v) catch; 1.0 end) > 0 || break; v = start(P, rng); end
        else; p = rand(rng) < .5 ? pool[j][argmin([a.tries for a in pool[j]])] : rand(rng, pool[j]); try; v, acc, st = walk!(P, H[j], p.v, rng, p.st); p.v = v; p.st = clamp(acc > NMOVE/2 ? 1.3st : st, .01, STEP); p.tries += 1; v = copy(v); s = start(P, rng); for i in u0[j]; v[i] = s[i]; end; catch x; x isa ERRS || rethrow(); p.tries += 5; deleteat!(pool[j], findfirst(a -> a === p, pool[j])); continue; end; end
        g = ini ? rand(rng, 2:nG) : j+1; while !ini && g < nG && rand(rng) < JUMP; g += 1; end      # groups j+1..g together
        kw = ini ? 0 : P.m-2-(j+1-iw); if 3 <= kw <= P.m-2; v = initk(P, v, kw, rng); elseif j+1 == nG-1; v = initk(P, v, 2, rng); end; mt = rand(rng) < PF ? 2 : 1; tm = time(); z, r, good = try; mt == 2 ? solve2(P, H[g], v) : solve1(H[g], v); catch x; x isa ERRS || rethrow(); (v, Inf, false); end; tries[j+1, g] += 1; ms[mt, g, 1] += 1; ms[mt, g, 2] += good; ms[mt, g, 3] += time()-tm; best[g] = min(best[g], r); if good; sv = tang(P, H[g], z); good = sv[4][GI[g]] > 1e-7 && (g == nG || cplx(P, z) == 0); end; sec[g] += time()-tt
        if good
            ok[j+1, g] += 1; j > 0 && (p.tries = max(0, p.tries-20)); if g < nG; add!(g, z, STEP); g >= 2 && open(fp, "a") do h; println(h, "{\"s\":$sd,\"j\":$g,\"v\":$z,\"end\":1}"); end
            else
                for _ in 1:300; cp2(P, z) == 0 && break; y = walk!(P, H[nG], z, rng, .2; n=1)[1]; cp2(P, y) <= 1.02cp2(P, z) && (z = y); end; z = walk!(P, H[nG], z, rng, .1; n=10)[1]; D = eqs(Q, DD.(z); detail=true); s = Float64.(D.sizes); sv = tang(P, H[nG], z)[4]; fine = cp2(P, z) == 0 && minimum(abs, s) > 1e-9
                @printf("%s r %.0e sv %.0e %.0e v %s sizes %s; %.0f s\n", fine ? "zero" : "degenerate", norm(H[nG].g(z)), sv[1], sv[GI[nG]], round.(z, digits=4), join([@sprintf("%.0e", a) for a in s], " "), time()-t0); flush(stdout); if fine; nz += 1; open(fz, "a") do h; println(h, "{\"op\":$op,\"w\":\"$wd\",\"e\":$e,\"K\":$K,\"I\":$(P.p.I),\"mk\":$mk,\"RR\":\"$RR\",\"v\":$(fillhom(P, z))}"); end; end
            end
        end
        if time()-tp > 30
            tp = time(); for (i, l) in enumerate(readlines(fp)); i > pos || continue; m = match(r"^\{\"s\":(\d+),\"j\":(\d+),\"v\":\[(.*)\],\"end\":1\}$", l); m === nothing && continue; pos = i; parse(Int, m[1]) == sd && continue; v = parse.(Float64, split(m[3], ",")); length(v) == n && add!(parse(Int, m[2]), v, STEP); end
            println("pools $(length.(pool)), ok/tries from pool j-1 to j, j+1, ..: $(join([join(["$(ok[a, b])/$(tries[a, b])" for b in a:nG], " ") for a in 1:nG], " | ")),  best $(join([@sprintf("%.0e", b) for b in best], " ")), lm ok/tries/s $(join([string(Int(ms[1, a, 2]), "/", Int(ms[1, a, 1]), "/", round(Int, ms[1, a, 3])) for a in 1:nG], " ")), path $(join([string(Int(ms[2, a, 2]), "/", Int(ms[2, a, 1]), "/", round(Int, ms[2, a, 3])) for a in 1:nG], " ")), zeros $nz, $(round(Int, time()-t0)) s"); flush(stdout)
        end
    end
end
main()
