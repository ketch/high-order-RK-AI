# zo.jl (zn.jl with starts chosen as the closest pairs of two large pools: for every live zero the nearest left end; the 5 % closest, one start for each cell of size .3 in the invariant numbers first).  zn.jl: (../order21/tmp/zl.jl with two changes: during a path the nodes 11, 12 and 11', 12' may be complex, and the reason for every stop is counted; after the arrival a walk in the five-parameter family makes them real).  zn.jl SEED SECONDS OUT LIVE.. (zr.jl) LEFT.. (sa.jl, sw.jl; names start with s) : joins live zeros and left ends (43 stages) by continuation in the difference of (x,q); output w (45)  (after yj.jl)
include("../left43r.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
rootsq(q) = (e = eigvals([0 0 -q[1];1 0 -q[2];0 1 -q[3]]); maximum(abs,imag(e))<1e-9*maximum(abs,e) ? sort(real(e)) : nothing)
feat(x, y) = [x;y]/(sum(abs,x)/5)
rightn(q) = 1 .-right43(q).x
disc(M) = (t = (M[1,1]-M[2,2])/2; t^2+M[1,2]*M[2,1])
"discriminants of the pairs 11, 12 and 11', 12' divided by the size of the matrices"
function discs(u); M = zero43([u[28:37];zeros(16)];up=15).R.M2; R = right17([u[14:27];zeros(5)];up=12).R.M2; [disc(M)/sum(abs2,M),disc(R)/sum(abs2,R)]; end
oku(u) = maximum(abs,u)<40
oke(u) = minimum(discs(u))>1e-9 && (r = trycatch(()->rightn([u[1:27];.1;.15])); r!==nothing && sep([0;u[1:5];r[[1;5:22]]])>2e-6)
const WHY = zeros(Int,6)       # arrived; number of Jacobians; step too small after: no contraction, first correction too large, not finite, size
"walk in the family until all nodes are real and separated"
function realize(u)
    g(x) = Fr43(x,zeros(8)); st = .03; val(u) = (d = minimum(discs(u)); d>1e-9 ? (oke(u) ? 2. : 1.) : d); v = val(u); n = 0
    while v<2 && n<150; n += 1; N = svd(ForwardDiff.jacobian(g,u);full=true).V[:,RR43+1:end]; y = u+N*(st*randn(rng,size(N,2))); ok = false; for _ in 1:6; d = trycatch(()->corr(g,y)); (d===nothing || !(norm(d)<.2)) && break; y += d; norm(d)<1e-9 && (ok = true; break); end; ok && oku(y) || (st *= .7; continue); v2 = val(y); if v2>=v; u = y; v = v2; st = min(.15,1.3st); else st = max(1e-4,.85st); end; end
    u,v,n
end
"one Newton correction with scaled rows"
function corr(g, x); r = g(x); J = ForwardDiff.jacobian(g,x); all(isfinite,J) || return nothing; sc = [1/max(1,norm(J[i,:])) for i in axes(J,1)]; S = svd(sc.*J); -S.V[:,1:RR43]*((S.U[:,1:RR43]'*(sc.*r))./S.S[1:RR43]); end
"continuation: steps controlled by the corrections (first correction below .1, then contraction)"
function path(u, de; s0=0., mj=200)
    why = 3; s = s0; h = .05; nj = 0; uo = u; so = s0; first = true
    while s<1
        nj>mj && (WHY[2] += 1; return u,s); s2 = min(1.,s+h); x = first ? u : u+(u-uo)*(s2-s)/(s-so); ok = false; g(v) = Fr43(v,(1-s2)*de); no = .1; n1 = 0.
        for it in 1:7; d = trycatch(()->corr(g,x)); nj += 1; d===nothing && (why = 5; break); n = norm(d); it==1 && (n1 = n); (isfinite(n) && n<no) || (why = it==1 ? 4 : 3; break); x += d; if n<1e-8; ok = true; break; end; no = .5n; end
        if ok && oku(x); uo = u; so = s; u = x; s = s2; h *= n1<.01 ? 2. : 1.2; h = min(h,.3); first = false; else h /= 3; ok && (why = 6); h<1e-4 && (WHY[why] += 1; return u,s); end
    end
    WHY[1] += 1; u,1.
end
function paths(u, de; m=5)
    u,s = path(u,de); bad = 0
    for _ in 1:m
        (s==1 || bad>2) && break; g(x) = Fr43(x,(1-s)*de); x = u; for _ in 1:4; J = ForwardDiff.jacobian(g,x); N = svd(J;full=true).V[:,RR43+1:end]; y = x+N*(.05*randn(rng,size(N,2))); ok = false; for _ in 1:6; d = corr(g,y); (d===nothing || norm(d)>.2) && break; y += d; norm(d)<1e-8 && (ok = true; break); end; ok && oku(y) && (x = y); end
        r = trycatch(()->path(x,de;s0=s)); r===nothing && continue; bad = r[2]>s+.01 ? 0 : bad+1; r[2]>=s && ((u,s) = r)
    end
    u,s
end
"distance of k to the nearest column of K"
function near1(K, k)
    m = Inf32
    @inbounds for j in axes(K,2)
        s = 0f0
        for i in 1:8; s += (K[i,j]-k[i])^2; end
        m = min(m,s)
    end
    sqrt(m)
end
function main()
    fs = [f for f in ARGS[4:end] if isfile(f)]; Z = reduce(vcat,[rd(f) for f in fs if !startswith(basename(f),"s")]); L0 = unique(h->round.(h,digits=6),reduce(vcat,[rd(f) for f in fs if startswith(basename(f),"s")])); L = Vector{Float64}[]; K0 = Vector{Float64}[]
    for h in L0; y = rootsq(q43(h)); y===nothing && continue; for e in (1,-1); g = e*h; g[IX[2:5].+1] = h[IX[2:5].+1]; push!(L,g); push!(K0,feat(sort(e*h[IX]),sort(e*y))); end; end; K = hc(K0)::Matrix{Float64}; io = open(ARGS[3],"a"); t0 = time(); n = ns = 0; ss = Float64[]; ds = Float64[]; tl = time(); fz(z) = feat(sort(z[1:5]),sort(z[6:8])); Z = [z for z in Z if length(z)>=27]; Kf = Float32.(K); DZ = [near1(Kf,Float32.(fz(z))) for z in Z]; o = sortperm(DZ); cells = Dict{Vector{Int},Int}(); best = Int[]; for i in o; c = round.(Int,fz(Z[i])/.3); m = get(cells,c,0); m<3 && (cells[c] = m+1; push!(best,i)); end; best = best[1:min(end,max(60,length(Z)÷20))]; println("closest pairs ",round.(DZ[best[[1,2,3,10,30,end]]],digits=3)," of ",length(Z)," cells ",length(cells)); println("live ",length(Z)," left ",length(L0)," with real q, both signs of the scale ",length(L)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," paths ",n," arrived ",ns," best s ",round.(sort(ss,rev=true)[1:min(end,6)],digits=2)," d ",round.(first(sort(ds),3),digits=2)," stops ",WHY); flush(stdout); end
        z = Z[best[1+floor(Int,length(best)*rand(rng)^1.5)]]; q = [z[1:27];.02+.4rand(rng);.02+.4rand(rng)]; fq(q) = feat(sort(q[1:5]),sort(q[6:8])); near(q) = (k = fq(q); minimum(sum(abs2,K[i,j]-k[i] for i in 1:8) for j in axes(K,2))); d0 = near(q); st = .04
        for _ in 1:rand(rng,0:40); a = trycatch(()->proj(f43,q+tang(f43,q,RK43)*(st*randn(rng,8)),RK43;tol=1e-10)); (a===nothing || !a[2] || maximum(abs,a[1])>10) && (st = max(.7st,1e-4); continue); y = trycatch(()->rightn(a[1])); (y!==nothing && sep([0;a[1][1:5];y[[1;5:22]]])>3e-5) || continue; d1 = near(a[1]); if d1<d0*1.02; q = a[1]; d0 = d1; st = min(1.4st,.2); else st = max(.85st,1e-4); end; end
        dj = vec(sum(abs2,K.-fq(q);dims=1)); j = partialsortperm(dj,1:min(8,length(dj)))[min(end,1+floor(Int,8*rand(rng)^2))]; d = sqrt(dj[j]); q[1:5] = sort(q[1:5])[invperm(sortperm(L[j][IX]))]; h = L[j]; f = sum(abs,q[1:5])/sum(abs,h[IX]); de = dofh43(h,f)-dof(q); u = [q[1:27];h[1:10]*f]; n += 1; push!(ds,d)
        n<=3 && println("start residual ",norm(Fr43(u,de))," sv ",round.(svdvals(ForwardDiff.jacobian(v->Fr43(v,de),u))[29:34],sigdigits=2)); r = n==1 ? paths(u,de) : trycatch(()->paths(u,de)); r===nothing && continue; u,s = r; push!(ss,s); n<=10 && (println("path ",n," d ",round(d,digits=2)," s ",round(s,digits=3)); flush(stdout)); s==1 || continue
        println("arrived: path ",n," d ",round(d,digits=2)," discriminants ",round.(discs(u),sigdigits=2)); r = trycatch(()->realize(u)); r===nothing && continue; u,v,nw = r; println("  walk of ",nw," steps: ",v," discriminants ",round.(discs(u),sigdigits=2)); flush(stdout); if v<2; open(io->println(io,join(u," ")),ARGS[3]*".cx","a"); continue; end
        hh = trycatch(()->hofL(u[28:37],dof(u[1:27]))); hh===nothing && continue; w = [u[1:27];q[28:29];lofh43(hh,1)]; println("arrived: residual of the full system ",norm(FJ43(w))," discriminant ",leftn43(w)[1]); flush(stdout); r = trycatch(()->proj(FJ43,w,RJ43;tol=1e-10)); if r!==nothing && r[2]; w = r[1]; elseif norm(FJ43(w))<1e-6; println("  kept without projection"); else println("  projection failed"); continue; end; ns += 1; println(io,join(w," ")); flush(io); nl = leftn43(w)[2]; nr = rightn(w[1:29]); Q = live43(w[1:29]); mo = maximum(abs,consist43(Q)[1])
        @printf("ALL %d d %.2f res %.0e sep %.0e moments %.0e |b| %.0e..%.0e tree %.4f sv %s\n  nodes %s\n",ns,d,norm(FJ43(w)),sep([nl;nr]),mo,minimum(abs.([Q.b1;Q.eta])),maximum(abs.([Q.b1;Q.eta])),tree43(Q),string(round.(svdvals(ForwardDiff.jacobian(FJ43,w))[37:40],sigdigits=2)),string(round.([nl;reverse(nr)],digits=3))); flush(stdout)
    end
    println("end: paths ",n," arrived ",ns)
end
main()
