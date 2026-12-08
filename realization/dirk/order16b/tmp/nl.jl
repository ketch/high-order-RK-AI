# nl.jl SEED SECONDS OUT ZEROS : tree equations GG = 0 in the linear family, by damped Newton steps of minimal norm from linear zeros with random k3', k4' and random walks
include("../full.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); G19(z) = [fl(z); GG(z)]
function proj(z; it=8); for _ in 1:it; r = fl(z); n = norm(r); n<1e-10 && return z,true; (isfinite(n) && n<1) || return z,false; J = ForwardDiff.jacobian(fl,z); all(isfinite,J) || return z,false; F = svd(J); d = F.V[:,1:14]*((F.U[:,1:14]'*r)./F.S[1:14]); norm(d)>.3 && return z,false; z -= d; end; z,norm(fl(z))<1e-9; end
good(Q,z) = sep([Q.cl;Q.y])>1e-3 && maximum(abs,z)<8
"one descent of |GG| inside the family"
function solve(z; maxit=80)
    Q = live(z); g = GG(z;Q=Q); la = 1e-3
    for it in 1:maxit
        norm(g)<1e-11 && return z,norm(g),it
        J = ForwardDiff.jacobian(fl,z); D = ForwardDiff.jacobian(x->GG(x),z); (all(isfinite,J) && all(isfinite,D)) || return z,norm(g),it; N = svd(J;full=true).V[:,15:19]; F = svd(D*N); st = false
        for _ in 1:12
            d = -N*(F.V*((F.S./(F.S.^2 .+la^2)).*(F.U'*g))); nd = norm(d); nd>.15 && (d *= .15/nd); z2,ok = proj(z+d)
            if ok; Q2 = live(z2); g2 = GG(z2;Q=Q2); if all(isfinite,g2) && norm(g2)<norm(g)*(1-1e-4) && good(Q2,z2); z = z2; g = g2; la = max(la/5,1e-12); st = true; break; end; end
            la *= 6
        end
        st || return z,norm(g),it
    end
    z,norm(g),maxit
end
function main()
    t0 = time(); io = open(ARGS[3],"a"); n = 0; tr = 0; best = Float64[]; k = 0
    while time()-t0<tmax
        Z = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]; z = copy(rand(rng,Z)); z[8:9] = .5randn(rng,2); tr += 1; r = 1.
        try
            N = svd(ForwardDiff.jacobian(fl,z);full=true).V[:,15:19]; for _ in 1:rand(rng,0:4); z2,ok = proj(z+N*(.06randn(rng,5))); ok && good(live(z2),z2) && (z = z2); end
            z,r,it = solve(z); push!(best,r); tr<=3 && println("try ",tr," |GG| ",r," it ",it," time ",time()-t0); flush(stdout); r<1e-10 || continue; Q = live(z); n += 1; m,a,b,_ = consist(z)
            D = ForwardDiff.jacobian(x->GG(x),z); s = svdvals(D*svd(ForwardDiff.jacobian(fl,z);full=true).V[:,15:19])
            n<=40 && @printf("SOL %d try %d |GG| %.0e res %.0e sep %.1e mom %.0e eta %.0e..%.1e max|A2| %.1e k34 %.2f %.2f sv %s nodes %s\n",n,tr,r,norm(fl(z)),sep([Q.cl;Q.y]),maximum(abs,m),minimum(abs,Q.eta),maximum(abs,[Q.eta;Q.b1]),maximum(abs,Q.A2),z[8],z[9],string(round.(s,sigdigits=2)),string(round.(allnodes(Q),digits=3))); println(io,join(z," ")); flush(io); flush(stdout)
        catch e; (e isa SingularException || e isa LinearAlgebra.LAPACKException || e isa ArgumentError) || rethrow(); end
    end
    println("tries ",tr," solutions ",n," best nonzero ",round.(sort(filter(>(1e-10),best))[1:min(end,10)],sigdigits=2))
end
main()
