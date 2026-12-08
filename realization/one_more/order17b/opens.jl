# opens.jl SEED SECONDS OUT: real openings (10,0) with diagonal C that satisfy also the opening equation (n^2 in F_6): z (9 numbers, unit d), refined to 80 digits
include("half17.jl"); setprecision(BigFloat, 300)
"validity: equal nodes only (4,5), (6,7) and w1 with one of 9, 10, 11; sigma = 0 there"
function valid(b)
    H, rs, mu, js = open14(b); c = Float64.(H.c); all(x->isnan(x) || x < 1e-30, js) || return false; maximum(rs) < 1e-40 || return false
    for i in 1:14, l in 1:i-1; abs(c[i]-c[l]) < 2e-3 || continue; (l, i) in ((4,5), (6,7)) && continue; (i in (12,13,14) && l in (9,10,11) && abs(H.c[i]-H.c[l]) < 1e-30) && continue; return false; end; true
end
if abspath(PROGRAM_FILE) == @__FILE__
    seed, Tm, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; isfile(out) && error("exists"); rng = MersenneTwister(seed); io = open(out, "w"); t0 = time(); n = c6 = c7 = cv = 0
    while time()-t0 < Tm; global n, c6, c7, cv; n += 1; r(s) = .5+s*randn(rng); z = [r(.6), r(1.), randn(rng), .3randn(rng), .3randn(rng), .3randn(rng), r(.8), r(.8), r(.8)]; z, f = lm(eqL, z, it=120); f < 1e-9 || continue; c6 += 1; m = mats(z)[2]; e = eigvals(m); minimum(abs.(e.-z[2])) > 1e-4 || continue       # branch with a Jordan block at stage 9
        z, f = lm(eq7, z, it=150); f < 1e-9 || continue; c7 += 1; b = BigFloat.(z); ok = false; try for _ in 1:20; M = ForwardDiff.jacobian(eq7, b); d = -M'*((M*M')\eq7(b)); norm(d) > 1 && break; b += d; norm(d) < 1e-75 && (ok = true; break); end; catch e; e isa ERRS || rethrow(); end; (ok && maximum(abs.(b)) < 1e3 && valid(b)) || continue
        cv += 1; H, = open14(b); v, p, q = nsq(H); s = hcat(p, q)[1:2,:]\v[1:2]; println(io, join(string.(b), " ")); flush(io); println(cv, " z ", round.(Float64.(b), digits=4), " nodes 8..11 ", round.(Float64.(H.c[8:11]), digits=4), " mixings ", round.(Float64.(s), sigdigits=4), " check ", Float64(abs(v[3]-p[3]*s[1]-q[3]*s[2]))); flush(stdout); end
    println("starts ", n, " six equations ", c6, " seven ", c7, " valid ", cv)
end
