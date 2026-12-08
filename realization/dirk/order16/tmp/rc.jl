# recovery of real right ends by continuation in (g,nu).  rc.jl ZEROS SEED SECONDS OUT NPLANT
include("../full7.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[2])); G = [v[7:16] for v in [parse.(Float64,split(l)) for l in eachline("start14.txt")]]
"(g,nu) of an end, differentiable"
function gnuof(p)
    R = genE3(p); U = ker(R[2][7:10],6); S = eltype(U); Mo = tab(basetype(S))[5]
    A = [JJ(U) TT(U) [U; zeros(S,1,2)]]; w = lsqv(A[:,1:5], -A[:,6]); w = [w; one(S)]; pp = U*w[1:2]; r = U*w[3:4]; s = -U*w[5:6]; c = lsqv([pp r], s); F = Mo[1:7,1:7]*Jv(pp); [F[2:6]/F[7]; c[2]], R[1]
end
function track(p, tgt; maxst=400)
    g0 = gnuof(p)[1]; s = 0.; h = .05; st = 0
    while s<1 && st<maxst
        st += 1; s2 = min(1,s+h); T = g0+(s2-s>0 ? s2 : 1)*(tgt-g0); f(q) = (a = gnuof(q); [a[1]-T; a[2]]); q = p; ok = false
        for it in 1:7; r = f(q); n = norm(r); n<1e-10 && (ok = true; break); isfinite(n) && n<3 || break; J = ForwardDiff.jacobian(f,q); all(isfinite,J) || break; F = svd(J); F.S[9]<1e-9 && break; d = F.V*((F.U'*r)./F.S); norm(d)>.6 && break; q -= d; end
        if ok && norm(q-p)<.5; p = q; s = s2; h = min(1.5h,.2); else; h /= 2.5; h<1e-5 && return p,s; end
        ok || continue                                                  # drift along the fiber towards moderate parameters; dropped if it leaves the regular region
        JN = ForwardDiff.jacobian(f,p); all(isfinite,JN) || return p,s
        N = svd(JN;full=true).V[:,10]; d = -dot(N,p)*.1*N; norm(d)>.05 && (d *= .05/norm(d)); q = p+d; good = true
        for it in 1:4; r = f(q); J = ForwardDiff.jacobian(f,q); if !(all(isfinite,r) && all(isfinite,J)); good = false; break; end; F = svd(J); q -= F.V*((F.U'*r)./F.S); all(isfinite,q) || (good = false; break); end
        good && norm(f(q))<1e-9 && norm(q-p)<.2 && (p = q)
    end
    p,s
end
function main()
    t0 = time(); tm = parse(Float64,ARGS[3]); P = Tuple{Vector{Float64},Vector{Float64}}[]
    while length(P)<500 && time()-t0<tm/4; for q in sample_gen(rng;G=G,ns=.3); g = gnuof(q[1:10])[1]; maximum(abs,g)<15 && push!(P,(q[1:10],g)); break; end; end
    np = parse(Int,ARGS[5]); Z = [parse.(Float64,split(l)) for l in eachline(ARGS[1])]; tg_ = np>0 ? [P[i][2] for i in 1:np] : [[q[5:9];q[10]] for q in Z]; io = open(ARGS[4],"a"); ok = zeros(Int,length(tg_)); tr = zeros(Int,length(tg_)); ms = zeros(length(tg_)); rk = [sortperm([norm(p[2]-t) for p in P]) for t in tg_]
    println("pool ",length(P)," time ",time()-t0); flush(stdout)
    while time()-t0<tm
        i = rand(rng,1:length(tg_)); k = tr[i]+1+(np>0 ? 1 : 0); k>length(P) && continue; tr[i] += 1; p,s = track(P[rk[i][k]][1],tg_[i]); ms[i] = max(ms[i],s); s<1 && continue; ok[i] += 1
        if np==0; q = Z[i]; z = [q[1:4];q[11:12];p[1:2];.1;.2;p[3:10];q[13:14]]; rs = norm(fl(z)); nd = 1 .- genE3(p)[3][5:10]; m,sg_,Q = consist(z); s2 = sep([0;z[1:2];z[5:6];Q.L.x13;nd;(1 .- z[19:20])])
            ok[i]<=2 && @printf("zero %d: res %.1e sep %.1e right nodes %s max p %.1f err %.0e moments %.1e bc^jt %.1e GG %s min eta %.0e\n",i,rs,s2,string(round.(nd,digits=3)),maximum(abs,p),Q.err,maximum(abs,m),maximum(abs,sg_)/maximum(abs,Q.tr),string(round.(GG(z),digits=3)),minimum(abs,Q.eta)); println(io,join(z," ")); flush(io); flush(stdout); end
    end
    println("tracks ",tr," arrived ",ok," largest s ",round.(ms,digits=2))
end
main()
