# ym.jl SEED SECONDS OUT WALK POOL,POOL,.. : 39 stages: node zeros (yw.jl) and real right ends 1'..15' with V2 in V3, by continuation from near pairs; then k16, x16.  Output z (12) | w (14) | k16 | x16
include("../match39.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
function main()
    Z = rd(ARGS[4]); Z = Z[unique(round.(Int,range(1,length(Z),length=min(length(Z),8000))))]; P = reduce(vcat,rd.(split(ARGS[5],","))); io = open(ARGS[3],"a"); t0 = time(); N = hcat([V2of(z) for z in Z]...); n = n1 = n2 = c = 0; fin = Float64[]; println("node zeros ",length(Z)); flush(stdout)
    while time()-t0<tmax
        C = Tuple{Float64,Vector{Float64}}[]; t1 = time()
        while time()-t1<5; w = trycatch(()->start(P,rng)); w===nothing && continue; r = trycatch(()->V815(w[1:14])); (r===nothing || !all(isfinite,r[2])) && continue; c += 1; a = vec(sum(abs2,r[2]'*N;dims=1)); a = a[1:2:end]+a[2:2:end]; i = argmax(a); push!(C,(2-a[i],[w[1:14];i])); end
        sort!(C;by=first); D0 = Tuple{Float64,Vector{Float64}}[]; t1 = time()
        for (d,x) in C; time()-t1>5 && break; q = [Z[Int(x[15])];x[1:14]]; G = V2of(q[1:12]); f(q) = H39(q,G,zeros(8,2),1.); r = f(q); J = ForwardDiff.jacobian(f,q); all(isfinite,J) || continue; F = svd(J); push!(D0,(norm((F.U[:,1:21]'*r)./F.S[1:21]),q)); end; sort!(D0;by=first); t1 = time()
        for (d,q) in D0
            (time()-t1>25 || time()-t0>tmax) && break; n += 1; r = trycatch(()->cont39(q;maxj=200,hmin=1e-5)); r===nothing && continue; push!(fin,1-r[2]); r[2]==1 || continue; q = r[1]; n1 += 1; G = V2of(q[1:12]); k16,x16,e,_ = stage16(G,V815(q[13:26])[2]); R = right17([q[13:26];zeros(5)];up=15); d0,nd = rnodes(R,[q[13:26];zeros(5)]); al = [nodesY(q[1:12])[[1;3:12]];nd[[1;5:15]];1-x16]; sp = sep(al); good = d0>0 && sp>3e-5 && maximum(abs.(al.-.5))<4 && e<1e-6; good && (n2 += 1; println(io,join([q;k16;x16]," ")); flush(io))
            (good ? n2<=8 : n1<=6) && (sv = svdvals(ForwardDiff.jacobian(x->H39(x,G,zeros(8,2),1.),q)); @printf("%s step %.2f sep %.0e d0 %.1e e16 %.0e k16 %.3f sv %s\n  left and middle %s right %s\n",good ? "GOOD" : "zero",d,sp,d0,e,k16,string(round.(sv[20:22],sigdigits=1)),string(round.(al[1:11],digits=3)),string(round.(al[12:end],digits=3))); flush(stdout))
        end
        isempty(fin) || println("t ",round(time()-t0)," ends ",c," cand ",length(D0)," shortest ",round.(first.(D0[1:min(end,3)]),sigdigits=2)," paths ",n," arrived ",n1," good ",n2," 1-s ",round.(sort(fin)[unique(clamp.([1,2,3,length(fin)÷4,length(fin)÷2],1,length(fin)))],sigdigits=2)); flush(stdout)
    end
end
main()
