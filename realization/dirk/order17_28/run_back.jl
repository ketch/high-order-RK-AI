# zeros of small.jl -> pairs of ends (g,nu,...).  run_back.jl IN SECONDS OUT [verbose]
include("back.jl"); include("lin28.jl"); BLAS.set_num_threads(1)
function main()
    rng = MersenneTwister(5); t0 = time(); io = open(ARGS[3],"a"); n = 0; nl = 0; nr = 0; nb = 0; vb = length(ARGS)>3; shown = 0
    for l in eachline(ARGS[1])
        time()-t0>parse(Float64,ARGS[2]) && break; z = parse.(Float64,split(l)); (abs(z[31])<1e-7 && abs(z[29]-z[30])>1e-3) || continue; n += 1; i1 = []; i2 = []
        A = ends([z[1:7] z[8:14]],z[29],rng;info=i1); B = ends([z[15:21] z[22:28]],1-z[30],rng;info=i2); nl += length(A)>0; nr += length(B)>0
        if vb && n<=6; println("zero ",n,"  left: ",i1); println("   right: ",i2); end
        for a in A, b in B
            q = [a;b]; r = norm(lin28(q)); nb += 1; println(io,join(q," ")); shown<8 && (shown += 1; sv = svdvals(ForwardDiff.jacobian(lin28,q)); @printf("pair: residual %.1e nodes %s k13 %.3f k16 %.3f max %.1f sv18.. %s\n",r,string(round.(nodes28(q),digits=3)),q[9],q[21],maximum(abs,q),string(round.(sv[16:22],sigdigits=2)))); end
        flush(io)
    end
    println("zeros ",n," with real left ends ",nl," right ",nr," pairs ",nb)
end
main()
