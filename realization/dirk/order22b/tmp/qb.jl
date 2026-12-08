# qb.jl SEED IN LINES.. : Newton's method in double precision on single joint zeros, reasons for rejected steps, effect of the metric factor; comparison with double-double
using Random, Printf; rng = MersenneTwister(parse(Int,ARGS[1])); include("../dbl22.jl"); BLAS.set_num_threads(1)
Z = load64([ARGS[2]]); println("zeros ",length(Z))
for l in parse.(Int,ARGS[3:end])
    z = Z[l]; b = better(DD.(z),20.); z = f64(b[1]); setz!(z); z = pr64(z,pinvF(Fz,z,RZ)); println("== zero ",l," merit ",b[2:3]); T = newt64(z); t = time(); for _ in 1:5; newt64(z); end; println("time of newt64 ",(time()-t)/5," |c| ",T.n," sv ",T.s)
    x = projD(Fz,DD.(z),RZ,T.G)[1]; println("sums double - double-double, relative ",round.((T.v-f64(raw5(lv(x))))./T.v,sigdigits=2)," correction change ",norm(T.P(f64(raw5(lv(x)))-T.v)))
    for _ in 1:3; y = rk34!(DD.(z)); y = f64(y); for ph in (.1,.3,1.); LPH[] = ph; gd = goodfrom(y); t = time(); r = nat64(y;good=gd,pr=false); println("k34 ",round.(y[44:45],digits=2)," factor ",ph," |c| ",newt64(y).n," -> ",r[2]," it ",r[3]," rejected (projection, good, correction) ",r[4]," time ",round(time()-t,digits=1)); end; LPH[] = .3; r = nat64(y;good=goodfrom(y),pr=true); flush(stdout); end
end
