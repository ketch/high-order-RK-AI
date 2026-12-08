# j2.jl SEED SECONDS OUT SOLS(z, tree equations solved) LEFTPOOL.. : stages 2..10 for a live solution: continuation from the pool in (x,q), then (M) inside the family; output z (23), p (16)
include("../newtS.jl"); include("../leftS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; BLAS.set_num_threads(1)
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
ins(y) = [y[1:13];zero(y[1]);y[14:15]]; del(p) = [p[1:13];p[15:16]]                                              # p without k12 = 0
key(v) = (l = sum(abs,v[1:4])/4; [v[1:4]/l;v[5]/l;v[6]/l^2])
scalep(p,f) = [p[1]*f;p[2];p[3:16].*f]
"joint system with fixed preconditioner; w = z (23), y (15)"
jf(w,P) = (z = w[1:23]; p = ins(w[24:38]); [fl(z);P*raw4(z);zres(p,zdata(z[1:6]));msq(p)])
const IDX = [1;2;5:15]
full(u,y0) = (y = [u[1:2];y0[3:4];u[3:13]]; ins(y))
"continuation of the left end from v0 to v1 (x1..x4, a, b); u (13) without k3, k4, k12; rank 12"
function contL(u, y0, v0, v1)
    s = 0.; h = .1; nj = 0; uo = u; so = 0.; first = true
    while s<1
        nj>250 && return nothing, s; s2 = min(1.,s+h); D = zdata(v0+s2*(v1-v0)); g(u) = zres(full(u,y0),D); x = first ? u : u+(u-uo)*(s2-s)/(s-so); ok = false
        for it in 1:6; r = g(x); n = norm(r); if n<1e-10; ok = true; break; end; isfinite(n) || break; nj += 1; S = svd(ForwardDiff.jacobian(g,x)); d = S.V[:,1:12]*((S.U[:,1:12]'*r)./S.S[1:12]); (norm(d)>.2 || !all(isfinite,d)) && break; x -= d; end
        if ok && maximum(abs,x)<20; uo = u; so = s; u = x; s = s2; h *= 1.7; first = false; else h /= 3; h<1e-4 && return nothing, s; end
    end
    u, 1.
end
function main()
    Z = rd(ARGS[4]); L = reduce(vcat,rd.(ARGS[5:end])); K = hc([key(q[1:6]) for q in L]); t0 = time(); io = open(ARGS[3],"a"); c = zeros(Int,5); pl = perms([1,2,3,4]); sc = [.3,.3,.3,.3,1.,1.]; println("solutions ",length(Z)," left pool ",length(L)); flush(stdout); rz = Float64[]; rj = Float64[]
    cand = Tuple{Float64,Int,Int,Int}[]; for (i,z) in enumerate(Z), (a,pm) in enumerate(pl); k = key([z[pm];z[5:6]]); d = vec(sum(abs2,(K.-k)./sc;dims=1)); for j in partialsortperm(d,1:3); push!(cand,(sqrt(d[j]),i,a,j)); end; end; sort!(cand); println("distances ",[round(cand[min(end,k)][1],sigdigits=2) for k in (1,10,100,1000)]); flush(stdout)
    for (d,i,a,j) in cand
        time()-t0>tmax && break; c[1] += 1; z = copy(Z[i]); z[1:4] = z[pl[a]]; q = L[j]; f = sum(abs,z[1:4])/sum(abs,q[1:4]); p = scalep(q[7:22],f); D = zdata(z[1:6]); idx = IDX; y0 = del(p); g(u) = zres(full(u,y0),D); l = f; v0 = [q[1:4].*f;q[5]*f;q[6]*f^2]; a1 = trycatch(()->contL(y0[idx],y0,v0,z[1:6])); a1===nothing && continue; push!(rz,1-a1[2]); a1[1]===nothing && continue; r = (a1[1],0.)
        y = [r[1][1:2];y0[3:4];r[1][3:13]]; nd = lefthalf(ins(y),z[1:6]).x; sep(nd)>1e-4 || continue; c[2] += 1; sv = svdvals(ForwardDiff.jacobian(g,y[idx])); c[2]<=8 && (@printf("LEFT d %.2g sol %d nodes %s sv %s M %s\n",d,i,string(round.(nd,digits=3)),string(round.(sv[11:13],sigdigits=2)),string(round.(msq(ins(y)),digits=3))); flush(stdout))
        P = precond(live(z)); for t in 1:6
            y1 = copy(y); t>1 && (y1[3:4] = .3*maximum(abs,z[1:4])*randn(rng,2)); b = trycatch(()->lm(w->jf(w,P),[z;y1];maxit=60,stepmax=.2)); b===nothing && continue; w,res,it = b; push!(rj,res); res<1e-9 || continue; nL = lefthalf(ins(w[24:38]),w[1:6]).x; Q = live(w[1:23]); s = sep([nL;Q.y]); c[3] += 1; sv = svdvals(ForwardDiff.jacobian(w->jf(w,P),w)); println(io,join([w[1:23];ins(w[24:38])]," ")); flush(io)
            c[3]<=10 && (@printf("ALL sep %.0e |b| %.0e max %.2g nodes %s sv %s\n",s,minimum(abs,[Q.b1;Q.eta]),maximum(abs,w),string(round.([nL;reverse(Q.y)],digits=3)),string(round.(sv[34:38],sigdigits=2))); flush(stdout))
        end
    end
    println("tries, left, all ",c," best left ",round.(first(sort(rz),5),sigdigits=2)," best all ",round.(first(sort(rj),5),sigdigits=2))
end
main()
