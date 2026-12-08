# fz.jl JOINED (fd.jl in the coordinates of fam22.jl) : derivative of the five tree sums in the family of joint zeros against difference quotients, rank of Fz, size of the region where the linearization holds
using Random, Printf; rng = MersenneTwister(1); include("../tree22.jl")
W = [zofw(rdd.(split(l))) for l in eachline(ARGS[1])]; g(w) = raw5(lv(w))
function test(i, w)
    setz!(w); G = pinvF(Fz,f64(w),RZ); a = projD(Fz,w,RZ,G); a[2] || return; z = a[1]; println("zero ",i," residual ",Float64(norm(Fz(z)))," singular values ",round.(svdvals(ForwardDiff.jacobian(Fz,f64(z)))[32:38],sigdigits=3)); N,G = tangDD(Fz,z,RZ); println("   F'N ",maximum(abs,f64(ddir(Fz,z,N)))); D = ddir(g,z,N); v = g(z); sc = 1 ./[norm(f64(D[j,:])) for j in 1:5]; println("   scaled sums ",round.(sc.*f64(v),sigdigits=3)," singular values ",round.(svdvals(sc.*f64(D)),sigdigits=3))
    d = randn(rng,10); d /= norm(d); for e in (1e-9,1e-7,1e-5,1e-4,1e-3,1e-2); x = projD(Fz,z+N*DD.(e*d),RZ,G); x[2] || (println("   ",e," projection failed"); PTR[] = true; projD(Fz,z+N*DD.(e*d),RZ,G); PTR[] = false; e>2e-3 && break; continue); q = f64((g(x[1])-v)/DD(e)); println("   step ",e," moved by the projection ",Float64(norm(x[1]-z-N*DD.(e*d))/e)," quotient-derivative ",round.(sc.*(q-f64(D*DD.(d))),sigdigits=2)," derivative ",round.(sc.*f64(D*DD.(d)),sigdigits=2)); end; flush(stdout)
end
for (i,w) in enumerate(W); trycatch(()->test(i,w)); end
