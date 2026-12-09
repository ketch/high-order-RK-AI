# Real stages 2..10 of both ends for zeros of lin28, by continuation from real ends (gnuof, track: copied from ../order16/tmp/both.jl).  both28.jl PAIRS SEED SECONDS OUT
include("full28.jl"); using Random, Printf; BLAS.set_num_threads(1)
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
    while length(P)<500 && time()-t0<tm/5; for q in sample_gen(rng;G=G,ns=.3); g = gnuof(q[1:10])[1]; maximum(abs,g)<15 && push!(P,(q[1:10],g)); break; end; end
    Z = filter(q->maximum(abs,q)<12 && norm(lin28(q))<1e-6, [parse.(Float64,split(l)) for l in eachline(ARGS[1])]); println("pool of real ends ",length(P),"  pairs ",length(Z)); flush(stdout); io = open(ARGS[4],"a"); n = 0; n1 = 0; n2 = 0
    near(t) = minimum(norm(p[2]-t) for p in P); sort!(Z,by=q->max(near(q[1:6]),near(q[13:18]))); Z = Z[1:min(end,400)]
    arrive(t,m) = (rk = sortperm([norm(p[2]-t) for p in P]); for k in rk[1:min(m,end)]; time()-t0>tm && break; p,s = track(P[k][1],t;maxst=120); s==1 && maximum(abs,p)<5 && return p; end; nothing)
    while time()-t0<tm
        q = Z[min(length(Z),1+floor(Int,length(Z)*rand(rng)^2))]; rand(rng)<.5 && (q = [q[13:24];q[1:12]]); n += 1; p = arrive(q[1:6],12); p === nothing && continue; n1 += 1; r = arrive(q[13:18],80); r === nothing && continue; n2 += 1
        z = [p;q[7:12];r;q[19:24]]; nd = allnodes28(z)
        @printf("BOTH res %.1e sep %.1e nodes %s max %.1f\n",norm(full28(z)),sep([nd[1];nd[5:24];nd[28]]),string(round.(nd,digits=3)),maximum(abs,z)); println(io,join(z," ")); flush(io); flush(stdout)
    end
    println("zeros tried ",n," first end real ",n1," both ",n2)
end
main()
