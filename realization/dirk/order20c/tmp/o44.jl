# o44.jl SEED SECONDS OUT [EXL] : 44 stages, g44 (op21.jl), V(8) free; output z (35) | order of the right nodes (5) | e1, e2, exl
include("../op21.jl"); include("../leftV.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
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
function main()
    t0 = time(); io = open(ARGS[3],"a"); c = zeros(Int,6); fin = Float64[]; tl = time(); rs = Dict(1=>0,2=>0,3=>0)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," tries, real, runs, zeros, separated, regular ",c," best ",round.(first(sort(fin),5),sigdigits=2)," median ",isempty(fin) ? 0 : round(sort(fin)[end÷2+1],sigdigits=2)," ex ",rs); flush(stdout); end
        V = vec(orth(randn(rng,8,2).*[.7^i for i in 1:8])); b = nothing
        for _ in 1:40; z = [V;(1.2rand(rng,9).-.1);.4randn(rng,10)]; c[1] += 1; R = trycatch(()->(L = rowsA(z[17:20],z[21:25],z[26:35]); p = pairR6(L.N,dataX(X6(orth(reshape(z[1:16],8,2))))); (L,p,eigb(p.A,p.T)))); (R===nothing || R[3]===nothing || maximum(abs,R[3].A)>1e4 || maximum(abs,R[1].A)>1e3) && continue; c[2] += 1; exl = length(ARGS)>3 ? parse(Int,ARGS[4]) : rand(rng,1:5); for o in PL, (e1,e2) in ((1,2),(1,3),(1,4),(2,3)); n = norm([R[2].m;resO(R[3],o,e1);R[3].A[o[e2],o[e2]];R[1].A[exl,exl]]); (b===nothing || n<b[1]) && (b = (n,z,o,e1,e2,exl)); end; end
        b===nothing && continue; _,z0,o,e1,e2,exl = b; f(z) = g44(z,o,e1,e2,exl); c[3] += 1; c[3]==1 && println("start ",b[1]," order ",o," ex ",e1,e2,exl," sv ",round.(svdvals(ForwardDiff.jacobian(f,z0)),sigdigits=2))
        r = c[3]==1 ? lmr(f,z0) : trycatch(()->lmr(f,z0)); r===nothing && continue; push!(fin,r[2]); (r[2]<1e-9 && maximum(abs,r[1])<50) || continue; c[4] += 1; z = r[1]; L = rowsA(z[17:20],z[21:25],z[26:35]); p = pairR6(L.N,dataX(X6(orth(reshape(z[1:16],8,2))))); M = eigb(p.A,p.T); nd = [0;1;z[17:25];M.l]; s = sep(nd); sv = svdvals(ForwardDiff.jacobian(f,z)); g = s>1e-4 && sv[19]>1e-8; s>1e-4 && (c[5] += 1); g && (c[6] += 1; println(io,join([z;o;e1;e2;exl]," ")); flush(io); k = 10e1+e2; rs[k] = get(rs,k,0)+1)
        (c[4]<=12 || (g && c[6]<12)) && (@printf("%s ex %d%d%d it %d res %.0e sep %.0e sv %s\n  nodes %s\n  left diag %s right diag %s max|a| %.1e\n",g ? "GOOD" : "zero",e1,e2,exl,r[3],r[2],s,string(round.(sv[17:21],sigdigits=1)),string(round.(nd,digits=3)),string(round.([L.A[i,i] for i in 1:5],digits=3)),string(round.([M.A[i,i] for i in o],digits=3)),maximum(abs,L.A)); flush(stdout))
    end
    println("end ",c)
end
main()
