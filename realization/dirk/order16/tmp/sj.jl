# linear zeros (16,25): pools of halves, all pairs screened, LM from the best pairs.  sj.jl SEED SECONDS MODE(gen|t7) OUT NPOOL
include("../halves.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); m7 = ARGS[3]=="t7"; np = parse(Int,ARGS[5])
hl(q) = m7 ? t7live(q) : genhalf(q); nl = m7 ? 8 : 12; nodesL(q) = m7 ? q[[1,6,7,8]] : genhalf(q).x[5:12]; G = [v[7:16] for v in [parse.(Float64,split(l)) for l in eachline("start14.txt")]]
ft(q) = (L = hl(q[1:nl]); R = genhalf(q[nl+1:end]); [L.E; R.E; joinres(L.U,R.U)[1]])
function pool(f, n); P = Vector{Vector{Float64}}(); err = 0; while length(P)<n; r = f(); append!(P, r); end; P; end
degen(q) = (L = hl(q[1:nl]); R = genhalf(q[nl+1:end]); j = joinres(L.U,R.U); sep([0; nodesL(q[1:nl]); j[3]; 1 .- R.x[5:12]; 1]) < 1e-4)
function main()
    t0 = time(); io = open(ARGS[4],"a"); tr = 0; ok = 0; best = Float64[]; round_ = 0
    while time()-t0 < tmax
        PL = pool(()->m7 ? sample_t7(rng) : sample_gen(rng;G=G), np); PR = pool(()->sample_gen(rng;G=G), np)
        UL = [hl(q) for q in PL]; UR = [genhalf(q) for q in PR]; round_==0 && @printf("equations of the sampled halves %.1e %.1e  pool time %.0f\n", maximum(norm(h.E) for h in UL), maximum(norm(h.E) for h in UR), time()-t0); round_ += 1
        c = Tuple{Float64,Int,Int}[]; NL = [[0;nodesL(q)] for q in PL]; NR = [[0;genhalf(q).x[5:12]] for q in PR]
        for i in 1:length(UL), j in 1:length(UR)
            jr = joinres(UL[i].U, UR[j].U); r = norm(jr[1]); x = jr[3]
            (r > 0.25 || abs(x-0.5) > 0.7) && continue
            (minimum(abs.(NL[i] .- x)) < 0.02 || minimum(abs.(NR[j] .- (1-x))) < 0.02) && continue
            minimum(abs(a-1+b) for a in NL[i], b in NR[j] if a+b != 0) < 3e-3 && continue
            push!(c, (r,i,j))
        end
        sort!(c); round_==1 && println("screened ",length(c)," best ",c[1][1]," 100th ",c[min(end,100)][1]," time ",time()-t0); flush(stdout)
        for (r0,i,j) in c[1:min(end,150)]
            time()-t0 > tmax && break
            tr += 1; q,res,it = lm(ft,[PL[i];PR[j]];maxit=120,stepmax=.2); push!(best,res)
            if res < 1e-9 && !degen(q); 
                R = genhalf(q[nl+1:end]); L = hl(q[1:nl]); j = joinres(L.U,R.U); nd = [0; nodesL(q[1:nl]); j[3]; 1 .- R.x[5:12]; 1]; sv = svdvals(ForwardDiff.jacobian(ft,q)); ok += 1; rk = m7 ? 17 : 18
                @printf("ZERO res %.0e it %d sep %.1e maxq %.1f k13 %.3f x13 %.3f g %.0e sv: ", res, it, sep(nd), maximum(abs,q), j[2], j[3], j[4]); println(round.(sv[rk-2:min(end,rk+2)],sigdigits=2)); flush(stdout); println(io, join(q," ")); flush(io)
            end
        end
    end
    println("zeros with degenerate ones ",count(<(1e-9),best)); println("rounds ",round_," tries ",tr," zeros ",ok," best ", round.(sort(filter(>(1e-9),best))[1:min(end,8)],sigdigits=2))
end
main()
