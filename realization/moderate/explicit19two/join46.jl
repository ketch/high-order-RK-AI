# join46.jl SEED SECONDS OUT IN..: from zeros of nod46.jl (findn.jl): random points on the curve, then Newton's method for all eleven equations of live46.jl (unknowns: curve parameter and ka, projected), confirmed in 200 bits
include("blib.jl"); include("pol.jl"); include("nod46.jl"); Random.seed!(parse(Int, ARGS[1])); const SEC = parse(Float64, ARGS[2]); const T0 = time(); const CT = zeros(Int, 5); const LS = Float64[]; tr(f) = try f() catch e; e isa Union{EX,PosDefException} ? nothing : rethrow() end
farn(v) = !(0.03 < v[7] < 2 && abs(v[8]) < 60 && maximum(abs.(v[5]*v[2:4])) < 3 && abs(v[5]*v[6]) < 3 && abs(v[5]) < 3); up(v, s, a) = [v[1:6]; s.y4; s.y3; a; v[7:8]]
pts = [(Int.(q[1:2]), q[3:10]) for f in ARGS[4:end] for q in (parse.(Float64, split(l)) for l in readlines(f))]; println("points ", length(pts)); const F = x->rd(Float64.(x))
while time()-T0 < SEC
    i, v = rand(pts); for _ in 1:rand(0:12); J = ForwardDiff.jacobian(w->nod(w, i).eq, v); z = svd(J; full=true).V[:,8]; q = tr(()->newtn(w->nod(w, i), v+z*0.08*randn(), 7; it=15)); (q === nothing || q[2] > 1e-6 || farn(q[1])) && continue; v = q[1]; end
    CT[1] += 1; s = nod(v, i); for a in (0.1:0.3:3.1).+0.3rand()
        u = up(v, s, a); q = tr(()->newtp(u, i, 11; it=80, tol=1e-9)); q === nothing && continue; push!(LS, q[2]); CT[2] += 1; w = q[1]; (q[2] < 3e-3 && abs(w[5]*w[6]) < 3 && 0.03 < w[10] < 2 && abs(w[8]) < 4 && abs(w[7]) < 4) || continue; CT[3] += 1; r = tr(()->newtbig(w, i)); (r === nothing || r[2] > 1e-20) && (println("not confirmed ", q[2]); continue)
        w = r[1]; t = sys46(w, i); J = svdvals(ForwardDiff.jacobian(x->sys46(x, i).eq, Float64.(w))); CT[4] += 1; y = rq(t.qy); X = rq(t.cq); println("ZERO ", i, " sv ", round.(J[[1,6,9,10,11]], sigdigits=2), " u ", F(w), " x ", F(w[5]*t.L.x), " s ", F(t.L.s), " y5 y4 y3 ", F([w[5]*w[6], w[7], w[8]]), " y1 y2 ", F(y), " 18' 19' ", F(X), " 20' ", F(t.x20), " di ", t.L.di > 0); flush(stdout)
        length(y) == 2 && length(X) == 2 && t.L.di > 0 && (CT[5] += 1); open(ARGS[3], "a") do io; println(io, join([i; w; Int(length(y) == 2); Int(length(X) == 2); Int(t.L.di > 0)], " ")); end
    end
end
println("curve points, Newton runs, candidates, zeros, real: ", CT, " corrections ", round.(sort(LS)[round.(Int, range(1, length(LS), length=min(12, length(LS))))], sigdigits=2))
