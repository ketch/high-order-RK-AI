# k25c.jl SEED SECONDS: where are the zeros of e11 = e12 = kappa11 = kappa12 = 0 (type t7 at (16,25))?  grid in (x,y), unknowns e, nu, x11, x12
include("../lin26.jl"); include("../poly16.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2])
function coef(n,ns); M = hc([evp(z,8) for z in ns]); a = lsqv(M,n); (a, norm(M*a-n)); end
function F(q); e,U,n11,n12 = mid2(U6of(tg(q[1],q[2],q[3]),q[4]),q[5],q[6]); N = compl(normcols([evp(q[1],8) evp(q[2],8) evp(q[5],8)])); M = compl(normcols([evp(q[1],8) evp(q[2],8) evp(q[6],8)])); [e;N'*n11;M'*n12]; end
t0 = time()
for (x,y) in ((.3,.8),(.8,.3),(.45,.9),(.5,.7)); out = []; n = 0; t1 = time()
    while time()-t1<tmax/4
        e = -1+3rand(rng); nu = -.2+1.4rand(rng); U6 = U6of(tg(x,y,e),nu); xs = filter(z->abs(z)>1e-4,cub(U6)); length(xs)==2 || continue; n += 1
        r = try lm(v->F([x;y;v]),[e;nu;xs];maxit=200,stepmax=.1,tol=1e-14) catch; continue end; q = [x;y;r[1]]; (r[2]<1e-8 && sep([0;q[[1,2,5,6]]])>1e-3 && maximum(abs,q)<10) || continue; any(norm(o[1][3:4]-q[3:4])<1e-3 for o in out) || push!(out,(q,r[2]))
    end
    println("x,y ",(x,y)," starts ",n," different zeros ",length(out))
    for (q,r) in out[1:min(end,6)]
        _,U,n11,n12 = mid2(U6of(tg(q[1:3]...),q[4]),q[5],q[6]); a = coef(n11,q[[1,2,5]]); b = coef(n12,q[[1,2,6]]); R4 = [a[1][1] a[1][2] a[1][3] 0; b[1][1] b[1][2] 0 b[1][3]]; c4 = q[[1,2,5,6]]; s = svdvals(normcols(Matrix([R4;R4.*c4']')))
        println("   q ",round.(q,digits=5)," res ",r," n11 ",round.(a[1]/norm(a[1]),digits=4)," n12 ",round.(b[1]/norm(b[1]),digits=4)," rank test (t exists if last = 0) ",round.(s,sigdigits=2)," sv ",round.(svdvals(ForwardDiff.jacobian(v->F([x;y;v]),q[3:6])),sigdigits=2))
    end
end
