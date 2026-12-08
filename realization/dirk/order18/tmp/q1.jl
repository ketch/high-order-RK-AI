# q1.jl SEED SECONDS OUT POOL.. : left ends of type S, option I; output x1..x4,a,b | p (16) as in zrecS.jl
include("../leftS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; BLAS.set_num_threads(1)
function main()
    P = reduce(vcat,rd.(ARGS[4:end])); t0 = time(); io = open(ARGS[3],"a"); c = zeros(Int,6); np = 0
    while time()-t0<tmax
        e = rand(rng,P)[1:10]; c[1] += 1; s0 = trycatch(()->starts(e)); s0===nothing && continue; c[2] += length(s0)
        for s in s0
            a = trycatch(()->lm(chain,[e;s];maxit=60,stepmax=.3)); (a===nothing || a[2]>1e-10 || maximum(abs,a[1])>12) && continue; w = a[1]; x1,x2 = w[11:12]; sv = svdvals(ForwardDiff.jacobian(chain,w)); C = chain(w;full=true); (sep([0;x1;x2])>5e-3 && sep(C.nd)>1e-3 && sv[7]>1e-7) || continue; c[3] += 1
            T3 = trycatch(()->thirds(C,x1,x2)); T3===nothing && continue
            for t3 in T3
                c[4] += 1; x3 = t3[1]; l = maximum(abs,[x1,x2,x3])
                for _ in 1:3
                    x4 = l*(1.4rand(rng)-.2); a4 = trycatch(()->fourth(C,x1,x2,x3,x4)); a4===nothing && continue; k4,r = a4; nd = [C.nd;x1;x2;x3;x4]; sep(nd)>1e-3 || continue; c[5] += 1; a6 = U6k(C.U6,x1); p = [w[1:2];.1;.15;w[3:10];a6;0.;t3[3];k4[2]]; v = [x1,x2,x3,x4,r[1],r[2]]; er = norm(zres(p,zdata(v)))
                    np += 1; np<=10 && (@printf("x %s q %s k %s er %.0e th %.2g nodes %s sv7 %.0e M %s\n",string(round.(v[1:4],digits=3)),string(round.(r,digits=3)),string(round.(p[13:16],digits=3)),er,w[2],string(round.(C.nd,digits=3)),sv[7],string(round.(msq(p),digits=2))); flush(stdout)); if er<1e-7; c[6] += 1; println(io,join([v;p]," ")); end
                end
            end
        end
        flush(io)
    end
    println("ends, starts, chain zeros, x3, with x4, written ",c)
end
"k11 from the element of U(6) that does not vanish at x1"
U6k(U6,x1) = (e = U6'*evp(x1,6); f = U6*unit(e); ev(Jv(f),x1)/ev(f,x1))
main()
