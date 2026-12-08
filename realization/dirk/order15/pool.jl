# Long random walks in the family of linear zeros that prefer separated nodes, moderate t and weights not close to 0. usage: pool.jl ZEROFILE SEED SECONDS OUT
include("solve_nl.jl")
function phi(z)
    A = C15.all_(z); s, m = nodesep(A); (s > SEP && m < MAXC) || return Inf; Q = A.Q; v = C15.nodes(A); b = abs.([Q.b1[C15.WL]; Q.eta]); t = [Q.t[C15.WL]; Q.tc]
    f = .7log10(maximum(abs,t))-log10(s)+.3log10(1/minimum(b))+.5log10(maximum(b)+1)+3sum(max(0,-x-.1)+max(0,x-1.1) for x in v); isfinite(f) ? f : Inf
end
function main3()
    zs = [parse.(Float64,split(l)) for l in eachline(ARGS[1])]; rng = MersenneTwister(parse(Int,ARGS[2])); io = open(ARGS[4],"a"); t0 = time(); tmax = parse(Float64,ARGS[3]); n = 0; acc = 0
    while time()-t0 < tmax
        z = zs[rand(rng,1:length(zs))]; length(z)==20 && (z = [z; .4randn(rng,2)]); ok(z) || continue
        f = phi(z); P, V, _ = frame(z); h = .05; dir = V*randn(rng,8); T = .25*rand(rng); best = f; bz = z; a0 = 0; f0 = f
        for k in 1:4000
            n += 1; y = retract(z+h/norm(dir)*dir, P); good = false
            if y !== nothing && norm(y-z) < 3h
                fy = phi(y); if fy < f || rand(rng) < exp((f-fy)/max(T,1e-3)); good = true; z, f = y, fy; end
            end
            if good; P, V, _ = frame(z); h = min(1.3h,.5); acc += 1; a0 += 1; dir = V*(V'*(dir/norm(dir)+.5randn(rng,22))); else; h = max(.75h,1e-3); dir = V*randn(rng,8); end
            f < best && (best = f; bz = z)
            (good && a0%100==0 && f < best+1) && (println(io, Base.join(string.(z)," ")); flush(io))
            time()-t0 > tmax && break
        end
        println(io, Base.join(string.(bz)," ")); flush(io); A = C15.all_(bz); s, m = nodesep(A)
        @printf("steps %d accepted %d phi %.2f -> %.2f sep %.1e maxt %.1e minb %.0e left %s right %s\n", n, acc, f0, best, s, maximum(abs,[A.Q.t;A.Q.tc]), minimum(abs,[A.Q.b1[C15.WL];A.Q.eta]), string(round.(A.L.x[[5,7,8,9,10,11]],digits=2)), string(round.(A.R.x[[5,6,7,8,9,10,11]],digits=2))); flush(stdout)
    end
end
if abspath(PROGRAM_FILE) == @__FILE__; main3(); end
