# nw.jl SEED SECONDS OUT NODEZEROS.. : random walk in the 8-parameter family of node zeros of order 22 (res22); output u (13), every third accepted point
include("../nod22.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
mer(u) = (n = nodu(u); s = sep(n); k2 = u[9]+u[11]*u[10]; .3*log(1+(.01/s)^2)+.5*sum(max(0,abs(x-.5)-.7)^2 for x in n)+.02*sum(abs2,u)+.1*log(1+(.02/k2)^2))
function main()
    W = [parse.(Float64,split(l)) for f in ARGS[4:end] for l in eachline(f)]; M = mer.(W); st = fill(.05,length(W)); io = open(ARGS[3],"a"); t0 = time(); n = a = 0
    while time()-t0<tmax
        i = rand(rng,eachindex(W)); u = W[i]; n += 1; r = trycatch(()->proj(res22,u+tang(res22,u,5)*(st[i]*randn(rng,8)),5)); (r===nothing || !r[2] || maximum(abs,r[1])>15) && (st[i] = max(.7st[i],1e-5); continue); m = mer(r[1]); isfinite(m) || continue
        if m<M[i] || rand(rng)<exp(-(m-M[i])/.5); W[i] = r[1]; M[i] = m; st[i] = min(1.2st[i],.3); a += 1; a%3==0 && println(io,join(r[1]," ")); else st[i] = max(.9st[i],1e-5); end
    end
    close(io); println("end ",n," ",a," median step ",sort(st)[(end+1)÷2])
end
main()
