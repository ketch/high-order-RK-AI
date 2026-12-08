# b3.jl SEED SECONDS OUT : left ends of type T', branch a_15,15 = 0, by steps: x1 from roots of H = Ju, LM; x2 from roots of a 2 x 2 minor, LM; x3 from roots of a determinant; x4 free.  Output h (18) as in leftV.jl
include("../leftV.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
rows0(Z) = [Z.R.P[:,1],Z.R.P[:,2],Z.n13,Z.n14]
ed(x::S, n) where S = (e = evp(x,n); e/sqrt(sum(abs2,e)))
"q (11) = g, k13, x13, k14, x14, x1: E (4), (Jf)(x1) = 0 for f in U(8) (4 numbers, rank 3), trivial zero x1 = 0 divided out"
function r1(q); Z = zeroV(q); U = ker(rows0(Z),8); l = .04*q[1]^2; a = q[7]^2+q[8]^2; [Z.E[1:3];Z.E[4]*sqrt((a+l)/a);sqrt((q[11]^2+l)/q[11]^2)*(JJ(U)'*ed(q[11],9))]; end
"q (13) = the same, x2, k16"
function r2(q); Z = zeroV(q); e1 = ed(q[11],9); U = ker([rows0(Z);[e1[1:8]]],8); l = .04*q[1]^2; d = one(q[1]); for x in (zero(q[1]),q[11]); a = (q[12]-x)^2+q[13]^2; d *= sqrt((a+l)/a); end; [r1(q[1:11]);d*(shift(JJ(U),U,q[13])'*ed(q[12],9))]; end
function main()
    io = open(ARGS[3],"a"); t0 = time(); c = zeros(Int,9); tl = time(); Eg(g) = (p = gp(g); genE3([p[1:2];p[5:12]])[1]); f1 = Float64[]; f2 = Float64[]; shown = 0
    while time()-t0<tmax
        c[1] += 1; u() = 1.5rand(rng)-.2; g = [.1+rand(rng);u();u();u();.3randn(rng);u()]; a = trycatch(()->lm(Eg,g;maxit=40,stepmax=.3)); (a===nothing || a[2]>1e-10 || maximum(abs,a[1])>5) && continue; g = a[1]; l = maximum(abs,g[1:4]); gr = collect(range(-.6l,2l,length=401)); c[2] += 1
        for _ in 1:3
            k13 = .3l*randn(rng); xs = trycatch(()->roots1(x->(z = zeroV([g;k13;x;.1;.2]); z.E[4]/sqrt(k13^2+x^2)), gr[1:8:end])); (xs===nothing || isempty(xs)) && (xs = [l*(1.5rand(rng)-.2)])
            for x13 in xs
                h = [g;k13;x13;.3l*randn(rng);l*(1.6rand(rng)-.2)]; Z = trycatch(()->zeroV(h)); Z===nothing && continue; u7 = ker([Z.nu[9],Z.nu[10],rows0(Z)...],7)[:,1]; H = Jv(u7); c[3] += 1
                for x1 in roots1(x->dot(evp(x,8),H)/(1e-9+x^2), gr)
                    abs(x1)>.03l || continue; r = trycatch(()->lm(r1,[h;x1];maxit=80,stepmax=.2)); r===nothing && continue; c[4] += 1; push!(f1,r[2]); q = r[1]; (r[2]<1e-10 && maximum(abs,q)<10 && abs(q[11])>.02l) || continue; c[5] += 1
                    Z = zeroV(q); e1 = evp(q[11],8); U = ker([rows0(Z);[e1]],8); JU = JJ(U); mi(x,i,j) = (e = evp(x,9); a = JU'*e; b = U'*e[1:8]; (a[i]*b[j]-a[j]*b[i])/(1e-9+x^3*(x-q[11])^2)); cand = roots1(x->mi(x,1,2), gr)
                    for x2 in cand
                        (abs(x2)>.03l && abs(x2-q[11])>.02l) || continue; e = evp(x2,9); a = JU'*e; b = U'*e[1:8]; k = dot(a,b)/dot(b,b); r = trycatch(()->lm(r2,[q;x2;k];maxit=80,stepmax=.2)); r===nothing && continue; c[6] += 1; push!(f2,r[2]); w = r[1]; (r[2]<1e-10 && maximum(abs,w)<10 && sep([0;w[11];w[12]])>.01l) || continue; c[7] += 1
                        Z = zeroV(w); U3 = ker([rows0(Z);[evp(w[11],8),evp(w[12],8)]],8); J3 = JJ(U3); dt(x) = (e = evp(x,9); a = J3'*e; b = U3'*e[1:8]; (a[1]*b[2]-a[2]*b[1])/(1e-9+x^3)/((x-w[11])^2+1e-9)/((x-w[12])^2+1e-9)); x3s = filter(x->sep([0;w[11];w[12];x])>.01l, roots1(dt, gr)); sv = svdvals(ForwardDiff.jacobian(r2,w))
                        shown<10 && (shown += 1; @printf("W q %s\n   sv %s x3 %s disc %.1e\n",string(round.(w,digits=3)),string(round.(sv[7:11],sigdigits=1)),string(round.(x3s,digits=3)),nodesV([w[1:10];w[11];w[12];0.;0.;zeros(4)])[1]); flush(stdout))
                        for x3 in x3s, _ in 1:3
                            e = evp(x3,9); a = J3'*e; b = U3'*e[1:8]; k17 = dot(a,b)/dot(b,b); U4 = ker([rows0(Z);[evp(w[11],8),evp(w[12],8),evp(x3,8)]],8)[:,1]; x4 = l*(1.6rand(rng)-.2); k18 = dot(evp(x4,9),Jv(U4))/dot(evp(x4,8),U4); hh = [w[1:12];x3;x4;0.;w[13];k17;k18]; c[8] += 1; d,nd = nodesV(hh); (d>0 && sep(nd[[1;5:18]])>1e-3l && maximum(abs,hh)<10) || continue; e2 = norm(resV(hh)); e2<1e-6 || continue
                            c[9] += 1; println(io,join(hh," ")); flush(io); c[9]<=8 && (@printf("GOOD er %.0e nodes %s k %s\n",e2,string(round.(nd,digits=3)),string(round.(hh[[7;9;15:18]],digits=3))); flush(stdout))
                        end
                    end
                end
            end
        end
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," counts ",c); flush(stdout); end
    end
    println("counts ",c," quantiles ",isempty(f1) ? 0 : round.(sort(f1)[max.(1,round.(Int,length(f1)*[.01,.1,.5]))],sigdigits=2)," ",isempty(f2) ? 0 : round.(sort(f2)[max.(1,round.(Int,length(f2)*[.01,.1,.5]))],sigdigits=2))
end
main()
