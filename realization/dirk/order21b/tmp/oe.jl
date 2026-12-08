# oe.jl SEED SECONDS OUT POOL.. : linear live system of order 22 with 47 stages (F22, right22.jl).  Level 1: real right end 1'..18' from the pools fixed; nodes x, y4..y6, f, y1, y3 and 19', 20' from the conditions for l_1 (13 numbers, 15 unknowns).  Level 2: walk in the 18-parameter family of level 1 that reduces the size of the Newton correction for the other nine equations, then Newton's method for all.  Output Q (35)
include("../right22.jl"); include("../op21.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = [parse.(Float64,split(l)) for f in ARGS[4:end] for l in eachline(f)]
defl(n; d=.01) = (f = 1.; for i in 2:length(n), j in 1:i-1; f *= 1+(d/(n[i]-n[j]))^2; end; sqrt(f))
"level 1 with all parameters free: Q (35), rank 4+3+10 = 17 (w1, w2 do not enter)"
F1(Q) = (R = right20(Q[14:35]); [R.E;R.e;joinR(Q[1:13],R.N10;part=1)])
"the other nine equations: JF-w in M_4 (6), flag (3)"
g9(Q) = (R = right20(Q[14:35]); W = words22(Q[1:8]); C = compl(hc([sg(10).*n for n in R.N10])); [C'*(W.JF-Q[9]*W.F-Q[10]*(W.tp-Q[13]*W.p));joinR(Q[1:13],R.N10)[19:21]])
"size of the Newton correction for g9 in the tangent space of F1 = 0; tangent space; correction"
function corr9(Q); N = tang(F1,Q,17); D = ForwardDiff.jacobian(g9,Q)*N; S = svd(D./[norm(D[i,:]) for i in 1:9]); r = g9(Q)./[norm(D[i,:]) for i in 1:9]; x = -S.V*((S.U'*r)./S.S); norm(x),N,N*x; end
function main()
    io = open(ARGS[3],"a"); t0 = tl = time(); c = zeros(Int,8); f1 = Float64[]; f2 = Float64[]; f3 = Float64[]; f4 = Float64[]; md(a,k) = isempty(a) ? NaN : round(sort(a)[max(1,length(a)÷k)],sigdigits=2)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," ends, real pencils, level-1 starts, converged, Newton runs, -, zeros, good ",c," level 1 ",md(f1,1000)," ",md(f1,10)," level 2a ",md(f2,1000)," ",md(f2,10)," Newton ",md(f3,1000)," ",md(f3,10)," |c| after the walk ",md(f4,1000)," ",md(f4,4)); flush(stdout); end
        w = trycatch(()->start(P,rng)); w===nothing && continue; c[1] += 1; e = trycatch(()->pencil(w)); e===nothing && continue; r = [real(x) for x in e if abs(imag(x))<1e-12 && abs(real(x)-.5)<1.3 && abs(real(x))>1e-6]; c[1]<=5 && println("pencil ",round.(e,sigdigits=3)); length(r)<2 && continue; c[2] += 1; r = shuffle(rng,r)[1:2]; v0 = [w[1:16];r]; abs(right20([v0;.1;.3;.1;.4]).e[1])+abs(right20([v0;.1;.3;.1;.4]).e[2])<1e-7 || (c[1]<=20 && println("17', 18': residual ",right20([v0;.1;.3;.1;.4]).e)); 
        for _ in 1:8
            c[3] += 1; a = [(-.1 .+1.2rand(rng,8));2randn(rng);-.2+1.4rand(rng);-.2+1.4rand(rng);.3randn(rng);rand(rng);.3randn(rng);rand(rng)]; ua(a) = [a[1:8];zero(a[1]);zero(a[1]);a[9:11]]; g(a) = (R = right20([v0;a[12:15]]); [R.e[3];joinR(ua(a),R.N10;part=1)]*defl([0;1;a[1:8];a[10:11]])); q = trycatch(()->lm(g,a;maxit=120,tol=1e-11,stepmax=.3)); q===nothing && continue; push!(f1,q[2]); (q[2]<1e-9 && maximum(abs,q[1])<12 && sep([0;1;q[1][1:8];q[1][10:11]])>1e-3) || continue; c[4] += 1; a = q[1]; c[4]<=2 && println("level 1: |r| ",q[2]," sv ",round.(svdvals(ForwardDiff.jacobian(g,a))[end-4:end],sigdigits=2)," ",round.(a,digits=3))
            R = right20([v0;a[12:15]]); W = words22(a[1:8]); C = compl(hc([sg(10).*n for n in R.N10])); uu = W.tp-a[11]*W.p; ww = (C'*[W.F uu])\(C'*W.JF); Q = [a[1:8];ww;a[9:11];v0;a[12:15]]; done = false; st = .05; m = trycatch(()->corr9(Q)); m===nothing && continue; push!(f2,m[1])
            for t in 1:80
                z = trycatch(()->proj(F1,Q+m[2]*(st*randn(rng,size(m[2],2)))+(rand(rng)<.5 ? min(.1,.1/m[1])*m[3] : 0*Q),17;tol=1e-9)); (z===nothing || !z[2] || maximum(abs,z[1])>15 || sep(nodu(z[1]))<1e-3) && (st = max(.7st,1e-3); continue); n = trycatch(()->corr9(z[1])); (n===nothing || !isfinite(n[1])) && continue; if n[1]<m[1] || rand(rng)<exp(-3*log(n[1]/m[1])); Q = z[1]; m = n; st = min(1.3st,.2); else; st = max(.85st,2e-3); end
                (m[1]<.5 || t%20==0) || continue; c[5] += 1; q = trycatch(()->natF(Q->trycatch(()->F22(Q)),Q;rk=26,tol=1e-9,maxit=50)); q===nothing && continue; push!(f3,q[2]); q[2]<1e-8 || continue; done = true; break
            end
            push!(f4,m[1]); done || continue; c[7] += 1; Q = q[1]; s = svdvals(ForwardDiff.jacobian(F22,Q)); good = sep(nodu(Q))>1e-3 && maximum(abs,Q)<15; good && (c[8] += 1; println(io,join(Q," ")); flush(io)); c[7]<=10 && (@printf("ZERO good %s res %.0e sep %.0e sv %s\n  nodes %s\n  right %s\n",good,norm(F22(Q)),sep(nodu(Q)),string(round.(s[23:29],sigdigits=2)),string(round.(nodu(Q),digits=3)),string(round.(Q[14:35],digits=3))); flush(stdout))
        end
    end
    println("end ",c)
end
main()
