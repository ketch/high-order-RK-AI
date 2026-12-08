# run31.jl SEED SECONDS OUT: zeros of the reduced problem of red31.jl (two-dimensional family) with real live nodes
include("red31.jl")
"least norm Newton with line search on G6, following the branch"
function solve6(u, br; it=60)
    f(u, br) = (b = chain(u, br)[1]; (cond6(u, b)[1], b[2])); r, br = f(u, br); n = norm(r); slow = 0
    for k in 1:it
        M = ForwardDiff.jacobian(u->G6(u, br), u); all(isfinite, M) || return u, br, Inf; w = max.(.1, abs.(u)); F = svd(M*Diagonal(w)); S = F.S; d = -w.*(F.V*((F.U'*r)./max.(S, 1e-10*S[1]))); a = min(1., .3/maximum(abs.(d./w))); ok = false
        while a > 1e-3; q = try f(u+a*d, br) catch e; e isa ERR2 ? nothing : rethrow() end; if q !== nothing && all(isfinite, q[1]) && norm(q[1]) < n*(1-.1a); slow = norm(q[1]) > .95n ? slow+1 : 0; u = u+a*d; r, br = q; n = norm(r); ok = true; break; end; a /= 2.5; end
        (!ok || slow > 8 || n < 1e-12) && break
    end
    u, br, n
end
function liveroots(e); e4 = e; C = [0. 0 0 -e4[1]; 1 0 0 -e4[2]; 0 1 0 -e4[3]; 0 0 1 -e4[4]]; eigvals(C); end
"all data at a zero: live nodes, t, nodes of the middle stages"
function data31(u, br)
    b = chain(u, br)[1]; f, e, (A, B, Q) = cond6(u, b); r = liveroots(e); maximum(abs.(imag.(r))) < 1e-9 || return nothing; nd = sort(real.(r)); c = u[1]; mom(f8) = [sum(f8[i]/c^i*CB[i+1,k+1] for i in 1:8) for k in 1:7]
    g, qv = b[3], b[4]; mg, ms, mJ, mq = mom(co(g)), mom(co([0;g])), mom(co(J(g))), mom(qv); X = dot(A, B)/dot(B, B)*1.; Xs = sum(ms[j+i-1]*e[i]*mg[j+i-1] for i in 1:0, j in 1:0; init=0.); H(m) = [m[i+j-1] for j in 1:3, i in 1:5]*e; X = dot(H(ms), H(mg))/dot(H(mg), H(mg)); th = dot(H(mq), H(mg))/dot(H(mg), H(mg))
    V = [x^k for k in 1:4, x in nd]; al = V\[mJ[1:4] (ms-X*mg)[1:4] (mq-th*mg)[1:4]]; F = svd(permutedims(al./sqrt.(sum(abs2, al, dims=1))), full=true); t = F.V[:,4]; (nd=nd, t=t/maximum(abs.(t)), sv=F.S, X=X, mid=1 .- c*[u[5], b[2], vv(b[5])], R=1 .- c*[1; u[3:4]])
end
if abspath(PROGRAM_FILE) == @__FILE__
    seed, Tm, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; isfile(out) && error("exists"); rng = MersenneTwister(seed); t0 = time(); n = nz = ok = 0; io = open(out, "w"); st = Float64[]
    while time()-t0 < Tm
        global n, nz, ok; r(a, b) = a+(b-a)*rand(rng); u0 = [r(.1,1.2), 1.5randn(rng), r(-.3,1.5), r(-.3,1.5), r(-.3,1.5), r(-4,0)]; B = try chain(u0, nothing) catch e; e isa ERR2 ? Any[] : rethrow() end; isempty(B) && continue; n += 1
        b = rand(rng, B); u, br, s = try solve6(u0, b[2]) catch e; e isa ERR2 ? (u0, 0., Inf) : rethrow() end; push!(st, s); s < 1e-9 || continue; nz += 1; d = data31(u, br); d === nothing && continue; a = [0; 1; d.nd; d.mid; 1-d.X; d.R]; gp = mingap(a); gp > 1e-5 || continue; ok += 1
        println(io, join([u; br], " ")); flush(io); ok < 16 && (println("res ", round(s, sigdigits=2), " gap ", round(gp, sigdigits=2), " u ", round.(u, digits=3), " br ", round(br, digits=3), " nodes ", round.(d.nd, digits=4), " t ", round.(d.t, sigdigits=3), " sv ", round.(d.sv, sigdigits=2)); flush(stdout))
    end
    println("starts ", n, " zeros ", nz, " real with gap: ", ok, " quantiles ", round.(sort(st)[1:max(1,n÷10):end], sigdigits=2))
end
