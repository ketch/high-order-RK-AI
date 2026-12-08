# k25.jl SEED SECONDS: type t7 at (16,25): q = x,y,e,nu,x11,x12; equations e11, e12, kappa11, kappa12
include("../poly16.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2])
function kap(n,x,y,z); N = compl(normcols([evp(x,8) evp(y,8) evp(z,8)])); N'*n; end
function F25(q; m=2); e,U,n11,n12 = mid2(U6of(tg(q[1],q[2],q[3]),q[4]),q[5],q[6]); m==1 ? [e;kap(n11,q[1],q[2],q[5])] : [e;kap(n11,q[1],q[2],q[5]);kap2(n11,n12,q)]; end
"n12 modulo n11 in the span of the evaluations at x, y, x11, x12"
function kap2(n11,n12,q); N = compl(normcols([evp(q[1],8) evp(q[2],8) evp(q[5],8) evp(q[6],8)])); N'*n12; end
u() = -.2+1.4rand(rng)
function main(m)
    t0 = time(); n = 0; tr = 0; dg = 0; best = Float64[]
    while time()-t0<tmax
        x,y = u(),u(); e = -1+3rand(rng); nu = u(); U6 = U6of(tg(x,y,e),nu); all(isfinite,U6) || continue; xs = cub(U6)
        for i in 1:length(xs), j in 1:length(xs); i==j && continue; q = [x,y,e,nu,xs[i],xs[j]]; (sep([0;q[[1,2,5,6]]])>.01 && maximum(abs,q)<3) || continue; tr += 1
            r = try lm(z->F25(z;m=m),q;maxit=80,stepmax=.1) catch; continue end; s = sep([0;r[1][[1,2,5,6]]]); (s<2e-3 || maximum(abs,r[1])>20) && (dg += 1; continue); push!(best,r[2]); r[2]<1e-9 || continue; n += 1; sv = svdvals(ForwardDiff.jacobian(z->F25(z;m=m),r[1])); n<=12 && @printf("m %d zero %s sep %.1e sv %s\n",m,string(round.(r[1],digits=4)),s,string(round.(sv,sigdigits=2))); flush(stdout)
        end
    end
    println("m ",m," starts ",tr," zeros ",n," degenerate ",dg," best nonzero ",round.(sort(filter(>(1e-9),best))[1:min(end,8)],sigdigits=2))
end
main(1); main(2)
