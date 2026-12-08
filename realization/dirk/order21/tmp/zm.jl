# zm.jl (as zl.jl, but for the visible system vis43, so without a real right end).  zm.jl SEED SECONDS OUT VISIBLE.. (zv.jl) LEFT.. (sa.jl, sw.jl; names start with s) : joins live zeros and left ends (43 stages) by continuation in the difference of (x,q); output y (19) | L (10)  (after yj.jl)
include("../left43r.jl")
"v (29) = y (19, vis43) | L (10); rank 14+11 = 25, four parameters"
Fvl(v, de) = [vis43(v[1:19]);resL(v[20:29],dof(v[1:19])+de)]
const RM43 = 25
okv(y) = (Y = vis43(y;full=true); (ab,x16,k16,e) = nodV(Y); a = [nodesZ(y[1:13]);ab;x16]; !any(isnan,ab) && sep(a)>1e-4 && maximum(abs.(a.-.5))<4); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
rootsq(q) = (e = eigvals([0 0 -q[1];1 0 -q[2];0 1 -q[3]]); maximum(abs,imag(e))<1e-9*maximum(abs,e) ? sort(real(e)) : nothing)
feat(x, y) = [x;y]/(sum(abs,x)/5)
"real nodes 11, 12; separated live nodes; sizes"
function oku(u); Z = zero43([u[20:29];zeros(16)];up=15); M = Z.R.M2; t = (M[1,1]+M[2,2])/2; t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1])>0 || return false; okv(u[1:19]) && maximum(abs,u)<40; end
"one Newton correction with scaled rows"
function corr(g, x); r = g(x); J = ForwardDiff.jacobian(g,x); all(isfinite,J) || return nothing; sc = [1/max(1,norm(J[i,:])) for i in axes(J,1)]; S = svd(sc.*J); -S.V[:,1:RM43]*((S.U[:,1:RM43]'*(sc.*r))./S.S[1:RM43]); end
"continuation: steps controlled by the corrections (first correction below .1, then contraction)"
function path(u, de; s0=0., mj=400)
    s = s0; h = .05; nj = 0; uo = u; so = s0; first = true
    while s<1
        nj>mj && return u,s; s2 = min(1.,s+h); x = first ? u : u+(u-uo)*(s2-s)/(s-so); ok = false; g(v) = Fvl(v,(1-s2)*de); no = .1; n1 = 0.
        for it in 1:7; d = trycatch(()->corr(g,x)); nj += 1; d===nothing && break; n = norm(d); it==1 && (n1 = n); (isfinite(n) && n<no) || break; x += d; if n<1e-8; ok = true; break; end; no = .5n; end
        if ok && trycatch(()->oku(x))===true; uo = u; so = s; u = x; s = s2; h *= n1<.01 ? 2. : 1.2; h = min(h,.3); first = false; else h /= 3; h<1e-5 && return u,s; end
    end
    u,1.
end
function paths(u, de; m=5)
    u,s = path(u,de); bad = 0
    for _ in 1:m
        (s==1 || bad>2) && break; g(x) = Fvl(x,(1-s)*de); x = u; for _ in 1:4; J = ForwardDiff.jacobian(g,x); N = svd(J;full=true).V[:,RM43+1:end]; y = x+N*(.05*randn(rng,size(N,2))); ok = false; for _ in 1:6; d = corr(g,y); (d===nothing || norm(d)>.2) && break; y += d; norm(d)<1e-8 && (ok = true; break); end; ok && trycatch(()->oku(y))===true && (x = y); end
        r = trycatch(()->path(x,de;s0=s)); r===nothing && continue; bad = r[2]>s+.01 ? 0 : bad+1; r[2]>=s && ((u,s) = r)
    end
    u,s
end
function main()
    fs = [f for f in ARGS[4:end] if isfile(f)]; Z = reduce(vcat,[rd(f) for f in fs if !startswith(basename(f),"s")]); L0 = unique(h->round.(h,digits=6),reduce(vcat,[rd(f) for f in fs if startswith(basename(f),"s")])); L = Vector{Float64}[]; K0 = Vector{Float64}[]
    for h in L0; y = rootsq(q43(h)); y===nothing && continue; for e in (1,-1); g = e*h; g[IX[2:5].+1] = h[IX[2:5].+1]; push!(L,g); push!(K0,feat(sort(e*h[IX]),sort(e*y))); end; end; K = hc(K0)::Matrix{Float64}; io = open(ARGS[3],"a"); t0 = time(); n = ns = 0; ss = Float64[]; ds = Float64[]; tl = time(); println("live ",length(Z)," left ",length(L0)," with real q, both signs of the scale ",length(L)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," paths ",n," arrived ",ns," best s ",round.(sort(ss,rev=true)[1:min(end,6)],digits=2)," d ",round.(first(sort(ds),3),digits=2)); flush(stdout); end
        q = rand(rng,Z); fq(q) = feat(sort(q[1:5]),sort(q[6:8])); near(q) = (k = fq(q); minimum(sum(abs2,K[i,j]-k[i] for i in 1:8) for j in axes(K,2))); d0 = near(q); st = .04
        for _ in 1:rand(rng,0:80); a = trycatch(()->proj(vis43,q+tang(vis43,q,14)*(st*randn(rng,5)),14;tol=1e-10)); (a===nothing || !a[2] || trycatch(()->okv(a[1]))!==true) && (st = max(.7st,1e-4); continue); d1 = near(a[1]); if d1<d0*1.02; q = a[1]; d0 = d1; st = min(1.4st,.2); else st = max(.85st,1e-4); end; end
        dj = vec(sum(abs2,K.-fq(q);dims=1)); j = partialsortperm(dj,1:min(8,length(dj)))[min(end,1+floor(Int,8*rand(rng)^2))]; d = sqrt(dj[j]); q[1:5] = sort(q[1:5])[invperm(sortperm(L[j][IX]))]; h = L[j]; f = sum(abs,q[1:5])/sum(abs,h[IX]); de = dofh43(h,f)-dof(q); u = [q[1:19];h[1:10]*f]; n += 1; push!(ds,d)
        n<=3 && println("start residual ",norm(Fvl(u,de))," sv ",round.(svdvals(ForwardDiff.jacobian(v->Fvl(v,de),u))[22:27],sigdigits=2)); r = n==1 ? paths(u,de) : trycatch(()->paths(u,de)); r===nothing && continue; u,s = r; push!(ss,s); n<=10 && (println("path ",n," d ",round(d,digits=2)," s ",round(s,digits=3)); flush(stdout)); s==1 || continue
        hh = trycatch(()->hofL(u[20:29],dof(u[1:19]))); hh===nothing && continue; (ds2,nl) = nodes43(hh); ns += 1; println(io,join(u," ")); flush(io); @printf("ALL %d d %.2f left residual %.0e disc %.0e sv %s\n  left nodes %s\n  right %s\n",ns,d,norm(res43(hh)),ds2,string(round.(svdvals(ForwardDiff.jacobian(v->Fvl(v,zeros(8)),u))[24:26],sigdigits=2)),string(round.(nl,digits=3)),string(round.(nodesZ(u[1:13]),digits=3))); flush(stdout)
    end
    println("end: paths ",n," arrived ",ns)
end
main()
