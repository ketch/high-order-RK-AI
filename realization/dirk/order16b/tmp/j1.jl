# j1.jl SEED SECONDS OUT NL NR KEEP: random search for linear zeros
include("../join.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); NL,NR,KP = parse.(Int,ARGS[4:6]); G = [v[7:16] for v in [parse.(Float64,split(l)) for l in eachline("start14.txt")]]
sp(z) = sep(nodes(z)[1])
function pl(n); out = []; while length(out)<n; c = -.1 .+1.2rand(rng,4); sep([0;c])<.03 && continue; for x in roots13(c); z = [c;x]; L = left5(z); (sep([0;z])>.01 && abs(L.e)<1e-12) && push!(out,(z,L.U)); end; end; out; end
function pr(n); out = []; while length(out)<n; for q in sample_gen(rng;G=G,ns=.5); maximum(abs,q)<6 || continue; R = genhalf(q); norm(R.E)<1e-7 && push!(out,(q,R.U)); end; end; out; end
function main()
    t0 = time(); best = Float64[]; tr = 0; ok = 0; dg = 0; io = open(ARGS[3],"a"); ro = 0
    while time()-t0<tmax
        B = pr(NR); t1 = time()-t0; A = pl(NL); t2 = time()-t0; c = Tuple{Float64,Int,Int}[]
        for i in 1:NL, j in 1:NR; jr = joinres(A[i][2],B[j][2]); r = norm(jr[1]); x = jr[3]; (r<.3 && abs(x-.5)<.7 && minimum(abs.(A[i][1].-x))>.015) && push!(c,(r,i,j)); end
        sort!(c); ro += 1; ro==1 && (println("times ",t1," ",t2," ",time()-t0," candidates ",length(c)," best ",c[1][1]); flush(stdout))
        cntA = zeros(Int,NL); cntB = zeros(Int,NR); k = 0
        for (r0,i,j) in c
            (cntA[i]>3 || cntB[j]>KP÷10) && continue; cntA[i] += 1; cntB[j] += 1; k += 1; (k>KP || time()-t0>tmax) && break; z = [A[i][1];B[j][1]]; tr += 1; res = 1.; s = 0.
            for ch in 1:15; z,res,it = lm(linres,z;maxit=15,stepmax=.2); s = sp(z); (res<1e-9 || it<15 || s<3e-3 || maximum(abs,z)>30 || (ch==4 && res>.03)) && break; end
            s<3e-3 && (dg += 1; continue); push!(best,res); res<1e-9 || continue; ok += 1; nd,k13,_ = nodes(z); sv = svdvals(ForwardDiff.jacobian(linres,z))
            @printf("ZERO res %.0e sep %.1e k %.3f max %.1f nodes %s sv ",res,s,k13,maximum(abs,z),string(round.(nd,digits=3))); println(round.(sv[11:17],sigdigits=2)); println(io,join(z," ")); flush(io); flush(stdout)
        end
    end
    println("rounds ",ro," tries ",tr," zeros ",ok," degenerate ",dg," best nonzero ",round.(sort(filter(>(1e-9),best))[1:min(end,10)],sigdigits=2))
end
main()
