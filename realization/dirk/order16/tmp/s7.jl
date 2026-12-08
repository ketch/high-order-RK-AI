include("../t7left.jl"); using Random, Printf
function smp(seed, n)
    rng = MersenneTwister(seed); cnt = 0; cs = 0
    sgr = [tan(a) for a in range(-1.57,1.57,length=81)]; yg = collect(range(-1.5,3.0,length=901))
    for k in 1:n
        r = [2*rand(rng)-.3 for _ in 1:3]; W = rand(rng)<.5 ? mulp([-r[1],1.],mulp([-r[2],1.],[-r[3],1.])) : mulp([-r[1],1.],[r[2]^2+r[3]^2,-2r[2],1.])
        u,v,b0,b1 = beline(W[1:3],1.); sc = norm(b0)/norm(b1)
        for s in roots1(s->s9(u,v,b0+s*sc*b1,1.)[1], sgr)
            be = b0+s*sc*b1; w6 = s9(u,v,be,1.)[2]; cs += 1
            for y in roots1(y->det10(u,v,w6,be,1.,y)[1]/(1e-9+abs(y)^3*abs(y-1)^2), yg)
                (abs(y)<.02 || abs(y-1)<.02) && continue
                d,A = det10(u,v,w6,be,1.,y); k10,t10 = stage10(A); cnt += 1; cnt<12 && @printf("w %s s %.3f y %.4f k10 %.3f t10/t9 %.3f |be| %.2e\n", string(round.(W[1:3],digits=3)), s, y, k10, t10, norm(be))
            end
        end
    end
    println("samples ",n," s-roots ",cs," halves ",cnt)
end
smp(1,400)
