# fd.jl JOINED : derivative of the five tree sums in the family of joint zeros against difference quotients, rank of FJ47, size of the region where the linearization holds
include("../full47.jl"); include("../natN22.jl"); using Random, Printf
rng = MersenneTwister(1); W = [rdd.(split(l)) for l in eachline(ARGS[1])]; lv(w) = live47(w[1:37]); g(w) = raw5(lv(w))
function test(i, w)
    G = pinvF(FJ47,f64(w),RJ47); a = projD(FJ47,w,RJ47,G); a[2] || return; z = a[1]; println("zero ",i," residual ",Float64(norm(FJ47(z)))," singular values ",round.(svdvals(ForwardDiff.jacobian(FJ47,f64(z)))[40:46],sigdigits=3)); N,G = tangDD(FJ47,z,RJ47); println("   F'N ",maximum(abs,f64(ddir(FJ47,z,N)))); D = ddir(g,z,N); v = g(z); sc = 1 ./[norm(f64(D[j,:])) for j in 1:5]; println("   scaled sums ",round.(sc.*f64(v),sigdigits=3)," singular values ",round.(svdvals(sc.*f64(D)),sigdigits=3))
    d = randn(rng,10); d /= norm(d); for e in (1e-9,1e-7,1e-5,1e-4,1e-3,1e-2); x = projD(FJ47,z+N*DD.(e*d),RJ47,G); x[2] || (println("   ",e," projection failed"); PTR[] = true; projD(FJ47,z+N*DD.(e*d),RJ47,G); PTR[] = false; e>2e-3 && break; continue); q = f64((g(x[1])-v)/DD(e)); println("   step ",e," moved by the projection ",Float64(norm(x[1]-z-N*DD.(e*d))/e)," quotient-derivative ",round.(sc.*(q-f64(D*DD.(d))),sigdigits=2)," derivative ",round.(sc.*f64(D*DD.(d)),sigdigits=2)); end; flush(stdout)
end
for (i,w) in enumerate(W); trycatch(()->test(i,w)); end
