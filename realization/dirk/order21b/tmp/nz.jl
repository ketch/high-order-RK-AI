# nz.jl SEED SECONDS OUT JOINTVIS,.. (jv.jl) POOL.. : real stages 1'..10' for joint visible zeros y (31) | L (10) of order 22 with 47 stages: walk in their 7-parameter family towards the pools of real ends in g = (g',nu') (y[14:19]), then continuation of the ten stages (conte of ../order21/tmp/zq.jl); no projection in double precision at the end.  Output w (53), for build47.jl
include("../full47.jl"); include("../vis22.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; const SC = [.004,.06,.3,.6,.6,.3]; const RV = 34
Fvl(v) = [vis22(v[1:31]);resL(v[32:41],dof(v[1:31]))]
discL(v) = (M = zero43([v[32:41];zeros(16)];up=15).R.M2; (M[1,1]-M[2,2])^2/4+M[1,2]*M[2,1]); discR(v) = (M = right12U(U6of(gg(v[14:18]),v[19])).M2; (M[1,1]-M[2,2])^2/4+M[1,2]*M[2,1])
okn(v) = (n = [nodu(v);1 .-v[[21,22,23,25,26,27,29,31]]]; sep(n)>1e-5 && maximum(abs.(n.-.5))<5 && maximum(abs,v)<40)
function conte(e, g0, g1)
    f(e,g) = (r = genE3(e); U = ker(r[2][7:10],6); [r[1];vec(compl(U6of(gg(g[1:5]),g[6]))'*U)]); s = 0.; h = .25; nj = 0; eo = e; so = 0.; first = true
    while s<1
        nj>150 && return nothing; s2 = min(1.,s+h); g = g0+s2*(g1-g0); x = first ? e : e+(e-eo)*(s2-s)/(s-so); ok = false
        for it in 1:6; r = f(x,g); n = norm(r); if n<1e-10; ok = true; break; end; isfinite(n) || break; nj += 1; S = svd(ForwardDiff.jacobian(x->f(x,g),x)); d = S.V[:,1:9]*((S.U[:,1:9]'*r)./S.S[1:9]); (norm(d)>.2 || !all(isfinite,d)) && break; x -= d; end
        if ok && maximum(abs,x)<20; eo = e; so = s; e = x; s = s2; h *= 1.7; first = false; else h /= 3; h<1e-4 && return nothing; end
    end
    e
end
function main()
    Z = reduce(vcat,[rd(f) for f in split(ARGS[4],",") if isfile(f)]); P = reduce(vcat,rd.(ARGS[5:end])); PG = hc([p[11:16] for p in P])./SC; near(g) = (d = vec(sum(abs2,PG.-g./SC;dims=1)); sqrt(minimum(d))); t0 = tl = time(); io = open(ARGS[3],"a"); c = zeros(Int,5); ds = Float64[]
    println("joint visible zeros ",length(Z)," distances to the pools ",round.([near(y[14:19]) for y in Z[1:min(end,12)]],sigdigits=2)," sv ",round.(svdvals(ForwardDiff.jacobian(Fvl,Z[1]))[33:35],sigdigits=2)," discriminants ",[(round(discL(y),sigdigits=1),round(discR(y),sigdigits=1)) for y in Z[1:min(end,6)]]); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," walks, steps, conts, ends, written ",c," d ",round.(first(sort(ds),5),sigdigits=2)); flush(stdout); end
        y = rand(rng,Z); st = .05; step(y,st) = (a = trycatch(()->proj(Fvl,y+tang(Fvl,y,RV)*(st*randn(rng,7)),RV;tol=1e-10)); a!==nothing && a[2] && okn(a[1]) ? a[1] : nothing); for _ in 1:rand(rng,0:30); a = step(y,st); a===nothing ? (st = max(.7st,1e-4)) : (y = a; st = min(1.3st,.3)); end; pen(y) = near(y[14:19])+3*max(0,-discL(y))+3*max(0,-discR(y)); d = pen(y); st = .05; c[1] += 1
        for _ in 1:rand(rng,[60,150,300]); c[2] += 1; a = step(y,st); a===nothing && (st = .7st; st<1e-5 && break; continue); d2 = pen(a); if d2<d || rand(rng)<exp(-(d2-d)/.01); y = a; d = d2; st = min(1.4st,.3); else st *= .85; end; st<1e-5 && break; end
        push!(ds,d); (discL(y)>0 && discR(y)>0) || continue; dd = vec(sum(abs2,PG.-y[14:19]./SC;dims=1))
        for i in partialsortperm(dd,1:15)
            c[3] += 1; e = trycatch(()->conte(P[i][1:10],P[i][11:16],y[14:19])); e===nothing && continue; c[4] += 1; hh = trycatch(()->hofL(y[32:41],dof(y[1:13]))); hh===nothing && continue; w = [y[1:13];e;y[20:31];.1;.15;lofh43(hh,1)]; r = norm(FJ47(w)); Q = trycatch(()->live47(w[1:37])); Q===nothing && continue; mo,bt = consist47(Q); nd = [leftn47(w)[2];Q.y]; println("joint residual ",r," moments ",maximum(abs,mo)," with t ",maximum(abs,bt)," sep ",sep(nd)," |b| ",extrema(abs.([Q.b1;Q.eta]))," tree sums ",round.(precond5(Q)*raw5(Q),sigdigits=2)); flush(stdout); (r<1e-3 && sep(nd)>1e-7) || continue; c[5] += 1; println(io,join(w," ")); flush(io); c[5]==1 && println("sv ",round.(svdvals(ForwardDiff.jacobian(FJ47,w))[41:45],sigdigits=2)," nodes ",round.(nd,digits=3))
        end
    end
    println("end ",c)
end
main()
