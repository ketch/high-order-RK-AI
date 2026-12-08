# o45w.jl SEED SECONDS OUT LEFT POOL.. : as o45.jl, but x_1..x_4 and the right end are free too; output (h is only the starting left end) h (18) | w (19) | y (5) | a (10) | order of the right nodes (5)
include("../op21.jl"); include("../leftV.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[5:end]]); LE = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]; const PL = perms([1,2,3,4,5])
function lmr(f, q; maxit=200, tol=1e-12, smax=.3)          # Levenberg-Marquardt with scaling by rows of J; f may return nothing
    r = f(q); n = norm(r); la = 1e-2
    for it in 1:maxit
        n<tol && return q,n,it; J = ForwardDiff.jacobian(f,q); all(isfinite,J) || return q,Inf,it; F = svd(J); g = F.U'*r; ok = false
        for _ in 1:14; d = -F.V*((F.S./(F.S.^2 .+(la*F.S[1])^2)).*g); nd = norm(d); nd>smax && (d *= smax/nd); r2 = f(q+d); if r2!==nothing; n2 = norm(r2); if isfinite(n2) && n2<n*(1-1e-5); q += d; r = r2; n = n2; la = max(la*.2,1e-14); ok = true; break; end; end; la *= 5; end
        ok || return q,n,it
    end
    q,n,maxit
end
function chk(q,x,D,o); p = pairR(rowsA(x,q[1:5],q[6:15]).N,D); M = eigb(p.A,p.T); M===nothing ? Inf : norm(resO(M,o,1)); end
function main()
    t0 = time(); io = open(ARGS[3],"a"); c = zeros(Int,6); fin = Float64[]; tl = time(); its = Int[]; rs = Dict(1=>0,2=>0,3=>0)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," tries, real, runs, zeros, separated, regular ",c," best ",round.(first(sort(fin),5),sigdigits=2)," median ",isempty(fin) ? 0 : round(sort(fin)[end÷2+1],sigdigits=2)," steps ",isempty(its) ? 0 : sum(its)/length(its)); flush(stdout); end
        w = start(P,rng); w===nothing && continue; D = dataX(XV(right17(w))); h = rand(rng,LE); h = h*((.6+.8rand(rng))/maximum(abs,h[11:14])); x = h[11:14]; b = nothing
        for _ in 1:60; q = [(1.2rand(rng,5).-.1);.4randn(rng,10)]; c[1] += 1; M = trycatch(()->(L = rowsA(x,q[1:5],q[6:15]); p = pairR(L.N,D); eigb(p.A,p.T))); (M===nothing || maximum(abs,M.A)>1e4) && continue; c[2] += 1; for o in PL; ex = 1; n = norm(res1(M,o)); (b===nothing || n<b[1]) && (b = (n,q,o,ex)); end; end
        b===nothing && continue; o = b[3]; f(q) = (R = right17(q[20:38]); L = rowsA(q[16:19],q[1:5],q[6:15]); p = pairR(L.N,dataX(XV(R))); M = eigb(p.A,p.T); M===nothing ? nothing : [res1(M,o);R.E]); c[3] += 1; q0 = [b[2];x;w]; c[3]==1 && println("start ",b[1]," order ",o," sv ",round.(svdvals(ForwardDiff.jacobian(f,q0)),sigdigits=2))
        r = c[3]==1 ? natF(f,q0) : trycatch(()->natF(f,q0)); r===nothing && continue; push!(fin,r[2]); push!(its,r[3]); (r[2]<1e-9 && chk(r[1],r[1][16:19],dataX(XV(right17(r[1][20:38]))),o)<1e-7) || continue; c[4] += 1; q = r[1]; w = q[20:38]; x = q[16:19]; L = rowsA(x,q[1:5],q[6:15]); p = pairR(L.N,dataX(XV(right17(w)))); M = eigb(p.A,p.T); nd = [0;1;x;q[1:5];M.l;(1 .-w[[12,13,14,16,18]])]; s = sep(nd); sv = svdvals(ForwardDiff.jacobian(f,q)); s>1e-4 && (c[5] += 1; println(io,join([h[1:10];x;h[15:18];w;q[1:15];o;1]," ")); flush(io)); g = s>1e-4 && sv[14]>1e-7; g && (c[6] += 1)
        c[4]<=15 && (@printf("%s it %d res %.0e sep %.0e sv %s order %s\n  nodes %s\n  left diag %s right diag %s max|a| %.1e\n",g ? "GOOD" : "zero",r[3],r[2],s,string(round.(sv[12:14],sigdigits=1)),string(o),string(round.(nd,digits=3)),string(round.([L.A[i,i] for i in 1:5],digits=3)),string(round.([M.A[i,i] for i in o],digits=3)),maximum(abs,L.A)); flush(stdout))
    end
    println("end ",c)
end
main()
