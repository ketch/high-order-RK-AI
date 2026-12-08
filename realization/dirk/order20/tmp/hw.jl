# hw.jl SEED SECONDS OUT NODEZEROS.. : random walk in the 2-parameter family fh = 0, all points with separated nodes are written: u (7) | n (8)
include("../hsys.jl"); include("../walk.jl"); using Random
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
function main()
    U = reduce(vcat,[rd(f) for f in ARGS[4:end]]); U = [u[1:7] for u in U]; io = open(ARGS[3],"a"); t0 = time(); n = 0; a = 0; st = fill(.03,length(U))
    while time()-t0<tmax
        i = rand(rng,eachindex(U)); n += 1; u = U[i]; r = trycatch(()->proj(fh,u+tang(fh,u,5)*(st[i]*randn(rng,2)),5;tol=1e-12)); if r===nothing || !r[2]; st[i] = max(.7st[i],1e-5); continue; end
        v = r[1]; (sep([0;1;v])>3e-3 && maximum(abs.(v.-.5))<.9) || (st[i] = max(.9st[i],1e-5); continue); st[i] = min(1.2st[i],.2); U[i] = v; a += 1; D = dath(v); println(io,join([v;D.n]," "))
    end
    close(io); println("steps ",n," accepted ",a)
end
main()
