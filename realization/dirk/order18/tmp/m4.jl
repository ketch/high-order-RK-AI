# m4.jl (as m3.jl; starting points: free choice of k3', k4' = z[14], z[15], which do not enter the linear equations, and short walks) SEED SECONDS OUT JOINED.. (output of j7.jl) : walk with the merit function in the 5-parameter family {fl = 0, left end of leftT.jl fits}, Newton's method for the four tree equations; 32 unknowns w = z (23), y (9); output w
include("../newtS.jl"); include("../leftT.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); W = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[4:end]]); BLAS.set_num_threads(1); const RW = 27
ins(y) = [gp(y[1:6]);y[7];zero(y[1]);y[8:9]]; FJ(w) = [fl(w[1:23]);zres(ins(w[24:32]),zdata(w[1:6]))]; rawJ(w) = raw4(w[1:23])
leftnodes(w) = lefthalf(ins(w[24:32]),w[1:6]).x
function merit(w); z = w[1:23]; Q = live(z); e = abs.([Q.b1;Q.eta]); T = abs.(Q.tr./Q.eta)/maximum(abs,Q.t); s = allnodes(Q); d = sep(s); dl = sep(leftnodes(w)[[1;5:14]]); .15*sum(log(1+(1e-2/x)^2) for x in e)+.3*log(1+maximum(e))+.5*log(1+(.02/d)^2)+.5*log(1+(.01/dl)^2)+.3*log(1+maximum(T))+.1*sum(max(0,abs(y-.5)-.6)^2 for y in s)+.02*sum(max.(0,abs.(w).-2).^2); end
function goodfrom(w0); Q0 = live(w0[1:23]); s0 = min(5e-4,sep(allnodes(Q0))/5); m0 = max(1e3,10maximum(abs,Q0.eta)); w->(Q = live(w[1:23]); sep(allnodes(Q))>s0 && sep(leftnodes(w)[[1;5:14]])>1e-4 && maximum(abs,w)<12 && maximum(abs,Q.eta)<m0); end
function newtJ(z; maxit=100, good=z->true, smax0=.15, tol=1e-11)
    la = 1e-3; smax = smax0; Q = live(z[1:23]); P = precond(Q); v = P*rawJ(z); D = zeros(0,0)
    for it in 1:maxit
        norm(v)<tol && return z,norm(v),it,D
        Nt = tang(FJ,z,RW); D = P*ForwardDiff.jacobian(rawJ,z)*Nt; all(isfinite,D) || return z,norm(v),it,D; S = svd(D); st = false
        for tr in 1:14
            d = -Nt*(S.V*((S.S./(S.S.^2 .+(la*S.S[1])^2)).*(S.U'*v))); nd = norm(d); nd>smax && (d *= smax/nd); z2,ok = proj(FJ,z+d,RW)
            if ok && good(z2); v2 = P*rawJ(z2); if all(isfinite,v2) && norm(v2)<norm(v)*(1-1e-3); z = z2; la = max(la/6,1e-14); st = true; break; end; end
            la *= 4; smax = max(smax/2,1e-6)
        end
        st || return z,norm(v),it,D
        smax = min(4smax,smax0); Q = live(z[1:23]); P = precond(Q); v = P*rawJ(z)
    end
    z,norm(v),maxit,D
end
function main()
    t0 = time(); io = open(ARGS[3],"a"); nr = 0; ns = 0; fin = Float64[]; tl = time(); W2 = [(w,trycatch(()->merit(w))) for w in W]; W2 = [a for a in W2 if a[2]!==nothing && isfinite(a[2])]; println("starts ",length(W)," merit ",[round(a[2],digits=1) for a in W2]); flush(stdout); cur = [a[1] for a in W2]
    while time()-t0<tmax && ns<parse(Int,get(ENV,"MAXSOL","1000"))
        i = rand(rng,1:length(cur)); w = cur[i]; for _ in 1:rand(rng,0:4); a = trycatch(()->(Nt = tang(FJ,w,RW); proj(FJ,w+Nt*(.06*randn(rng,5)),RW))); (a!==nothing && a[2]) || continue; m = trycatch(()->merit(a[1])); (m!==nothing && isfinite(m) && m<W2[i][2]+4) && (w = a[1]); end; rand(rng)<.5 && (cur[i] = w)
        c = Tuple{Float64,Vector{Float64}}[]; for _ in 1:120; x = copy(w); x[14:15] = [.02+.6rand(rng),.02+.6rand(rng)].*rand(rng,[-1,1],2); r = trycatch(()->(Q = live(x[1:23]); (norm(precond(Q)*raw4(x[1:23];Q=Q)),merit(x)))); (r===nothing || !isfinite(r[1]) || !isfinite(r[2])) && continue; push!(c,(log10(r[1])+.25r[2],x)); end; isempty(c) && continue; sort!(c,by=first)
        for q in c[1:min(end,4)]
            nr += 1; r = trycatch(()->newtJ(q[2];good=goodfrom(q[2]))); r===nothing && continue; push!(fin,r[2]); r[2]<1e-9 || continue; ns += 1; z2 = r[1]; Q = live(z2[1:23]); ms,bt = consist(Q); b = [Q.b1;Q.eta]; println(io,join(z2," ")); flush(io); nL = leftnodes(z2)
            @printf("SOL %d run %d start %d it %d r %.0e sep %.0e |b| %.0e..%.0e mom %.0e sv %s\n  nodes %s\n",ns,nr,i,r[3],r[2],sep([nL;Q.y]),minimum(abs,b),maximum(abs,b),maximum(abs,ms),string(round.(svdvals(r[4]),sigdigits=2)),string(round.([nL;reverse(Q.y)],digits=3))); flush(stdout)
        end
        if time()-tl>15; tl = time(); println("t ",round(time()-t0)," runs ",nr," sol ",ns," best ",round.(first(sort(filter(>(1e-9),fin)),4),sigdigits=2)); flush(stdout); end
    end
end
main()
