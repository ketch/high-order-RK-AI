# y1.jl SEED SECONDS OUT : left ends of leftT.jl; output v (6), p (16), g (6)
include("../leftT.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); U6k(U6,x1) = (e = U6'*evp(x1,6); f = U6*unit(e); ev(Jv(f),x1)/ev(f,x1))
function main()
    t0 = time(); io = open(ARGS[3],"a"); c = zeros(Int,6); np = 0; tl = time(); Eg(g) = (p = gp(g); genE3([p[1:2];p[5:12]])[1])
    while time()-t0<tmax
        u() = 1.5rand(rng)-.2; g = [.1+rand(rng);u();u();u();.3randn(rng);u()]; c[1] += 1; a = trycatch(()->lm(Eg,g;maxit=40,stepmax=.3)); (a===nothing || a[2]>1e-10 || maximum(abs,a[1])>5) && continue; g = a[1]; p = gp(g); c[2] += 1
        if c[2]==1; q = [p;zeros(4)]; println("E ",norm(Eg(g))," M for two pairs (k3,k4): ",msq(q)," ",msq([gp(g;k3=.23,k4=-.31);zeros(4)])); flush(stdout); end
        s0 = trycatch(()->starts([p[1:2];p[5:12]])); s0===nothing && continue
        for s in s0
            a = trycatch(()->lm(chainT,[g;s];maxit=60,stepmax=.3)); (a===nothing || a[2]>1e-10 || maximum(abs,a[1])>8) && continue; w = a[1]; x1,x2 = w[7:8]; C = chainT(w;full=true); l = max(abs(x1),abs(x2)); (sep([0;x1;x2])>5e-3 && sep(C.nd[[1;5:10]])>1e-3) || continue; sv = svdvals(ForwardDiff.jacobian(chainT,w)); c[3] += 1; T3 = trycatch(()->thirds(C,x1,x2)); T3===nothing && continue; p = gp(w[1:6])
            for t3 in T3, _ in 1:4
                x3 = t3[1]; x4 = max(l,abs(x3))*(1.4rand(rng)-.2); a4 = trycatch(()->fourth(C,x1,x2,x3,x4)); a4===nothing && continue; k4,r = a4; sep([C.nd[[1;5:10]];x1;x2;x3;x4])>1e-3 || continue; P = [p;U6k(C.U6,x1);0.;t3[3];k4[2]]; v = [x1,x2,x3,x4,r[1],r[2]]; er = norm(zres(P,zdata(v))); er<1e-7 || continue; c[4] += 1
                println(io,join([v;P;w[1:6]]," ")); c[4]<=6 && (@printf("nodes %s er %.0e sv %s M %s\n",string(round.([C.nd;v[1:4]],digits=3)),er,string(round.(sv[4:8],sigdigits=1)),string(round.(msq(P),sigdigits=1))); flush(stdout))
            end
        end
        if time()-tl>15; tl = time(); println("t ",round(time()-t0)," starts, ends, chains, written ",c[1:4]); flush(stdout); flush(io); end
    end
    println(c)
end
main()
