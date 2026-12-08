# l44.jl (44 stages, order 21; with left ends of x22.jl: 48 stages, order 22) SEED SECONDS OUT EXL LEFT POOL.. : 44 stages, middle block by levels (lev44.jl): after each level Newton's method (natF) for all equations so far, with x and the right end free; output q (33) | exl; OUT.4: zeros after level 4; EXL: explicit left middle stage (5: only level 5 changes)
include("../lev44.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[6:end]]); const EXL = parse(Int,ARGS[4]); LE = [parse.(Float64,split(l)) for l in eachline(ARGS[5])]; const NX = length(LE[1])==25 ? 5 : 4; xof(h) = NX==5 ? h[16:20] : h[11:14]          # left ends with 25 numbers (leftX.jl): order 22 with 48 stages
ry() = -.1+1.2rand(rng); kk() = .3randn(rng)
nodq(q0, K) = (q = q0[NX-3:end]; c = [1-q[21]]; y = [q[22]]; K>1 && (push!(c,1-q[23]); push!(y,q[24])); for k in 3:K; i = LV[k-1]; push!(c,1-q[i+1]); push!(y,q[i+3]); end; [0;1;q0[1:NX];(1 .-q[[16,17,18,20]]);c;y])
const TG = [30,40,40,40,1000]
"size of the first Newton correction"
function c1(f, q); r = f(q); J = jac(f,q); (J===nothing || !all(isfinite,J)) && return Inf; (rk = size(J,1)==22 ? 21 : size(J,1); S = svd(J); norm((S.U[:,1:rk]'*r)./S.S[1:rk])); end
function main()
    t0 = time(); io = open(ARGS[3],"a"); i4 = open(ARGS[3]*".4","a"); nt = zeros(Int,5); lv = zeros(Int,5); cb = [Float64[] for _ in 1:5]; tl = time(); Q = [Vector{Float64}[] for _ in 1:5]
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," tries ",nt," reached ",lv," |c| of failures ",[round.(first(sort(a),3),sigdigits=2) for a in cb]); flush(stdout); end
        av = [k for k in 1:5 if k==1 || !isempty(Q[k-1])]; lo = [k for k in av if length(Q[k])<TG[k]]; k = rand(rng)<.6 && !isempty(lo) ? lo[1] : av[end]; q0 = Float64[]
        if k==1; w = start(P,rng); w===nothing && continue; h = rand(rng,LE); q0 = [xof(h)*((.6+.8rand(rng))/maximum(abs,xof(h)));w[1:16]]; else q0 = rand(rng,Q[k-1]); end
        rk = k==5 && EXL>0 ? 21 : 0; f(q) = G44x(q,k,EXL;nx=NX); b = nothing; cand = Tuple{Float64,Vector{Float64}}[]; for _ in 1:80; q = [q0;k<3 ? [ry(),ry()] : [ry(),kk(),ry()]]; r = trycatch(()->f(q)); r===nothing && continue; n = norm(r); (isfinite(n) && sep(nodq(q,k))>.003) && push!(cand,(n,q)); end; isempty(cand) && continue; sort!(cand,by=first); for a in cand[1:min(end,10)]; n = trycatch(()->c1(f,a[2])); n===nothing && continue; (b===nothing || n<b[1]) && (b = (n,a[2])); end; b===nothing && continue; nt[k] += 1
        r = nt[k]==1 ? natF(f,b[2];rk=rk) : trycatch(()->natF(f,b[2];rk=rk)); nt[k]==1 && println("level ",k," first |c| ",b[1]," equations ",length(f(b[2]))," unknowns ",length(b[2])," |c| ",r===nothing ? 0 : r[2]); r===nothing && continue; ex = EXL
        if k==5 && EXL==0 && r[2]<1e-4          # double root: one left stage is explicit; polish with this condition
            D = G44(r[1],5;full=true,nx=NX); d = [diagk(D,i) for i in 1:5]; ex = argmin(abs.(d)); println("near zero |c| ",r[2]," left diag ",round.(d,sigdigits=2)," sep ",sep(nodq(r[1],5))); r = trycatch(()->natF(q->G44x(q,5,ex;nx=NX),r[1];rk=21)); r===nothing && continue; println("   polished |c| ",r[2]," res ",norm(G44x(r[1],5,ex;nx=NX))); flush(stdout)
        end
        (r[2]<1e-9 && sep(nodq(r[1],k))>5e-4 && maximum(abs,r[1])<20 && norm(f(r[1]))<1e-8) || (push!(cb[k],r[2]); continue); lv[k] += 1; q = r[1]; push!(Q[k],q); length(Q[k])>300 && popfirst!(Q[k]); k==5 && (println(io,join([q;ex]," ")); flush(io)); k==4 && (println(i4,join(q," ")); flush(i4))
        if lv[k]<=3; s = svdvals(ForwardDiff.jacobian(q->G44x(q,k,ex;nx=NX),q)); D = G44(q,k;full=true,nx=NX); d = k==5 ? round.([diagk(D,i) for i in 1:5],digits=4) : 0; @printf("level %d res %.0e sep %.0e sv %s left diag %s\n  nodes %s\n",k,norm(D.res),sep(nodq(q,k)),string(round.(s[max(1,end-3):end],sigdigits=2)),string(d),string(round.(nodq(q,k),digits=3))); flush(stdout); end
    end
    println("end ",nt," ",lv)
end
main()
