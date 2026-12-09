# random starts for small.jl.  run_small.jl SEED SECONDS OUT
include("small.jl")
rng = MersenneTwister(parse(Int,ARGS[1])); tm = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function main()
    t0 = time(); io = open(ARGS[3],"a"); tr = 0; nz = 0; cnt = Dict{Any,Int}()
    while time()-t0<tm
        z = [randn(rng,28); rand(rng); rand(rng); randn(rng)*.3*rand(rng,0:1)]; tr += 1; z,r,it = lm(small,z;maxit=150,stepmax=1.)
        r<1e-10 || continue; nz += 1; sv = svdvals(ForwardDiff.jacobian(small,z)); L,R = sp8(z); sl = svdvals(L); sr = svdvals(R); rk = count(>(1e-7),sv)
        key = (rk,count(>(1e-7),sl),count(>(1e-7),sr),abs(z[31])>1e-6,abs(z[29]-z[30])>1e-6); cnt[key] = get(cnt,key,0)+1
        println(io,join(z," ")); cnt[key]<=3 && @printf("x %.4f y %.4f a %.2e rank %d (%.1e %.1e) left %s right %s max %.1f\n",z[29],z[30],z[31],rk,sv[min(rk,24)],rk<24 ? sv[rk+1] : 0,string(round.(sl[3:5],sigdigits=2)),string(round.(sr[3:5],sigdigits=2)),maximum(abs,z))
    end
    println("starts ",tr," zeros ",nz); println("(rank, dim left, dim right, a != 0, x != y): number"); for (k,v) in cnt; println(k," ",v); end
end
main()
