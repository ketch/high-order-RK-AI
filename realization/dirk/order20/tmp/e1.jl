# e1.jl SEED D : zeros of the node equations of strM only (D = 8: three, D = 9: one): k5, k4, k3, singular values
include("../str.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); const d = parse(Int,ARGS[2]); const ns = d==8 ? 3 : 6; f(v) = strM(v[1:4],v[5:9],v[10:9+ns],d).res; BLAS.set_num_threads(1)
function go()
    n = 0; nz = 0; fin = Float64[]
    while n<400 && nz<16
        n += 1; v = [1.1rand(rng,9).-.05;.3randn(rng,ns)]; r = trycatch(()->lm(f,v;maxit=100,stepmax=.2)); r===nothing && continue; push!(fin,r[2]); r[2]<1e-11 || continue; v = r[1]; sep([0;v[1:9]])>1e-3 || continue; nz += 1; a = strM(v[1:4],v[5:9],v[10:9+ns],d); S5 = 2/v[9]+sum(2/(v[9]-x) for x in v[1:4]); S4 = 2/v[8]+sum(2/(v[8]-x) for x in [v[1:4];v[9]])
        ch = d==8 ? svdvals(hcat(normcols(a.chk),unit(chainp(v[1:4],v[5:9],d)[1][1:d]))) : zeros(1); r2 = d==8 ? norm(rt19(a.M)) : 0.; @printf("it %d x %s y %s k %s 1/S5 %.4f 1/S4 %.4f sv %s chk %s right %.1e\n",r[3],string(round.(v[1:4],digits=3)),string(round.(v[5:9],digits=3)),string(round.(a.k,digits=4)),1/S5,1/S4,string(round.(svdvals(ForwardDiff.jacobian(f,v)),sigdigits=2)),string(round.(ch,sigdigits=1)),r2); flush(stdout)
    end
    println("starts ",n," zeros ",nz," smallest ",first(sort(fin),5))
end
go()
