# wa.jl SEED SECONDS OUT : left ends of type S' (leftW.jl), branch k15 = 0, by steps: x1 from a 2 x 2 determinant, x2 from H(x2) = 0 and LM for the end, x3 from a 3 x 3 determinant, x4 free.  Output h (19)
include("../leftW.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); ev(f, x) = dot(evp(x,length(f)),f)
"a (12) = g, k13, x13, x1, k14, x2, s2 (k15 = 0)"
r2(a) = (h = [a;zero(a[1])]; resW(h;up=2))
function main()
    io = open(ARGS[3],"a"); t0 = time(); c = zeros(Int,7); tl = time(); Eg(g) = (p = gp(g); genE3([p[1:2];p[5:12]])[1]); f2 = Float64[]
    while time()-t0<tmax
        c[1] += 1; v() = 1.5rand(rng)-.2; g = [.1+rand(rng);v();v();v();.3randn(rng);v()]; a = trycatch(()->lm(Eg,g;maxit=40,stepmax=.3)); (a===nothing || a[2]>1e-10 || maximum(abs,a[1])>5) && continue; g = a[1]; l = maximum(abs,g[1:4]); gr = collect(range(-.6l,2l,length=401)); c[2] += 1
        for _ in 1:3
            k13 = .3l*randn(rng); xs = trycatch(()->roots1(x->zeroW([g;k13;x]).E[4]/sqrt(k13^2+x^2), gr[1:8:end])); xs===nothing && continue
            for x13 in xs
                Z = trycatch(()->zeroW([g;k13;x13])); Z===nothing && continue; U7 = ker([Z.nu[9],Z.nu[10],rowsW(Z)...],7); A = U7[:,1]; B = U7[:,2]; JA = Jv(A); JB = Jv(B); c[3] += 1
                for x1 in roots1(x->(ev(A,x)*ev(JB,x)-ev(B,x)*ev(JA,x))/(1e-12+x^4), gr)
                    abs(x1)>.03l || continue; k14 = (ev(A,x1)*ev(JA,x1)+ev(B,x1)*ev(JB,x1))/(ev(A,x1)^2+ev(B,x1)^2); u = A*ev(B,x1)-B*ev(A,x1); H = Jv(u); JH = Jv(H)
                    for x2 in roots1(x->ev(H,x)/(1e-12+x^2)/((x-x1)^2+1e-12), gr)
                        sep([0,x1,x2])>.02l || continue; c[4] += 1; r = trycatch(()->lm(r2,[g;k13;x13;x1;k14;x2;ev(JH,x2)/ev(JH,x1)];maxit=80,stepmax=.2)); r===nothing && continue; push!(f2,r[2]); a = r[1]; (r[2]<1e-10 && maximum(abs,a)<15 && sep([0;a[9];a[11]])>.01l) || continue; c[5] += 1
                        Z = zeroW(a); e1 = evp(a[9],9); U = ker([rowsW(Z);[unit(evp(a[9],8)),unit(evp(a[11],8))]],8); JU = JJ(U); M(x) = [JU'*e1 U'*evp(x,8) JU'*evp(x,9)]; d3(x) = (m = M(x); det(m)/((1e-9+x^4)*((x-a[9])^2+1e-9)*((x-a[11])^2+1e-9)))
                        for x3 in roots1(d3,gr), _ in 1:3
                            sep([0,a[9],a[11],x3])>.01l || continue; m = M(x3); s3,k16 = m[:,1:2]\m[:,3]; U4 = ker([rowsW(Z);[unit(evp(x,8)) for x in (a[9],a[11],x3)]],8); J4 = JJ(U4); x4 = l*(1.6rand(rng)-.2); s4,k17 = [J4'*e1 U4'*evp(x4,8)]\(J4'*evp(x4,9)); h = [a;0.;x3;s3;k16;x4;s4;k17]; c[6] += 1
                            d,nd = nodesW(h); (d>0 && sep(nd[[1;5:17]])>1e-3l && maximum(abs,h)<30) || continue; e = norm(resW(h)); e<1e-7 || continue; c[7] += 1; println(io,join(h," ")); flush(io)
                            c[7]<=5 && (s = svdvals(ForwardDiff.jacobian(x->resW([x[1:12];0.;x[13:18]]),h[[1:12;14:19]])); @printf("GOOD er %.0e nodes %s q %s k %s sv %s\n",e,string(round.(nd,digits=3)),string(round.(qW(h),digits=2)),string(round.(h[[7,10,13,16,19]],digits=3)),string(round.(s[11:15],sigdigits=1))); flush(stdout))
                        end
                    end
                end
            end
        end
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," counts ",c," LM ",isempty(f2) ? 0 : round.(sort(f2)[max.(1,round.(Int,length(f2)*[.01,.1,.5]))],sigdigits=2)); flush(stdout); end
    end
    println("end ",c)
end
main()
