# za.jl SEED SECONDS OUT : zeros of resZ (43 stages), as ya.jl: eight nodes and y3 with the five equations rZ5, then w1,w2,f,y1 from the rest of the rank condition.  Output z (13)
include("../pat43.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function defl(s, u; d=.02); k2 = s[1]+s[3]*s[2]; n = [0;u;s[4];s[5]+(1+s[3])*k2;s[5]]; f = 1+(d/k2)^2; for i in 10:length(n), j in 1:i-1; f *= 1+(d/(n[i]-n[j]))^2; end; sqrt(f); end
function main()
    io = open(ARGS[3],"a"); t0 = time(); c = zeros(Int,5); fin = Float64[]; tl = time(); rankY(words43(rand(rng,8)),[.1,.2,.3,.4,.6]); rZ5(rand(rng,9))
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts, node sets, LM, zeros, good ",c," residuals ",round.(first(sort(fin),4),sigdigits=2)); flush(stdout); end
        c[1] += 1; u = [-.1+1.2rand(rng) for _ in 1:9]; r = trycatch(()->lm(rZ5,u;maxit=80,tol=1e-12,stepmax=.3)); (r===nothing || r[2]>1e-11 || maximum(abs.(r[1].-.5))>1.5 || sep([0;1;r[1]])<3e-3) && continue; y3 = r[1][9]; u = r[1][1:8]; sv5 = svdvals(ForwardDiff.jacobian(rZ5,r[1])); sv5[5]>1e-7 || continue; c[2] += 1; c[2]<=4 && (println("nodes ",round.(r[1],digits=3)," sv ",round.(sv5,sigdigits=1)); flush(stdout)); W = words43(u); g(x) = (s = [x;y3]; rankY(W,s).res*defl(s,u))
        for _ in 1:30
            c[3] += 1; s = [.3randn(rng,2);2randn(rng);-.2+1.4rand(rng)]; r = trycatch(()->lm(g,s;maxit=50,tol=1e-12,stepmax=.4)); r===nothing && continue; push!(fin,r[2]); (r[2]<1e-11 && maximum(abs,r[1])<8) || continue; c[4] += 1; z = [u;r[1];y3]; a = svdvals(ForwardDiff.jacobian(resZ,z)); D = resZ(z;full=true); m = svdvals(hcat(D.B.M8,D.B.JM,D.B.TM)); n = nodesZ(z); sp = sep(n); good = sp>3e-3 && a[7]>1e-7 && m[6]>1e-5 && maximum(abs.(n.-.5))<3; good && (c[5] += 1; println(io,join(z," ")); flush(io))
            (good ? c[5]<=6 : c[4]<=3) && (@printf("%s it %d res %.0e sep %.0e sv %s M %s\n  x %s y4..6 %s w1,w2,f %s y1..y3 %s k2 %.3f k4 %.3f k5 %.3f\n",good ? "GOOD" : "zero",r[3],r[2],sp,string(round.(a[5:9],sigdigits=1)),string(round.(m[5:8],sigdigits=1)),string(round.(u[1:5],digits=3)),string(round.(u[6:8],digits=3)),string(round.(z[9:11],digits=3)),string(round.(n[11:13],digits=3)),D.X.k2,D.A.k4,D.A.k5); flush(stdout))
        end
    end
    println("end ",c)
end
main()
