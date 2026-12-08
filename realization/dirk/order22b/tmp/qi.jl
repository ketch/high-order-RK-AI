# qi.jl IN LINES.. : why does the projection onto Fz = 0 fail for steps along the Newton correction?  Blocks of unknowns: nodes u (1:13), 20'..16' (14:21), left end (22:31), 1'..10' (32:41), 13' (42:43); blocks of equations: nodes, 20'..16', left end, 13', ten stages
using Random, Printf; rng = MersenneTwister(1); include("../dbl22.jl"); BLAS.set_num_threads(1); L = readlines(ARGS[1])
BU = [1:13,14:21,22:31,32:41,42:43]; BE = [1:7,8:85,86:97,98:116,117:128]
for l in parse.(Int,ARGS[2:end])
    w = zofw(rdd.(split(L[l]))); setz!(w); z = f64(projD(Fz,w,RZ,pinvF(Fz,f64(w),RZ))[1]); setz!(z); c = [(y = rkw!(copy(z)); (dlog(vecs(lv(y)))[1],y)) for _ in 1:100]; sort!(c,by=first); y = c[1][2]; T = newt64(y); println("== ",l," distance ",c[1][1]," |c| ",T.n," singular values ",round.(T.G.s[[1:5;28:35]],sigdigits=2)); d = T.N*T.c; println("step by blocks ",[round(norm(d[b]),sigdigits=2) for b in BU])
    for la in (.3,.1,.03,.01)
        x = y+la*d; println(" step ",la); for it in 1:5; r = Fz(x); e = app(T.G,r); println("   residual ",[round(norm(r[b]),sigdigits=2) for b in BE]," correction ",[round(norm(e[b]),sigdigits=2) for b in BU]); x -= e; norm(e)<1e-8 && break; norm(e)>2 && break; end
    end
    J = ForwardDiff.jacobian(Fz,y); for (n,e,u) in (("nodes, right, left",1:97,1:31),("ten stages",117:128,32:41),("nodes, right",1:85,1:21),("left, given nodes",86:97,22:31)); println(n," ",round.(svdvals(J[e,u]),sigdigits=2)); end; flush(stdout)
end
