# left39.jl: left end of type T' (explicit): stages 1..14 with Z = {2,..,14}, live stages 15..18 = evaluations at x1..x4.  Unit d = c_4 = c_5 = 1.
# z = k, x8, x9, x10, x11, x12, x13, x1 : eight unknowns; equations: stages 9, 11, 12 exist (3), J f(x1) = 0 for f in U_7(13) (4, rank 3).  NOTES.md, Section 3
include("pol.jl")
function leftspaces(z::Vector{T}) where T
    k, x8, x9, x10, x11, x12, x13 = z[1:7]; o = one(T); n0 = zero(T); res = T[]
    p3 = pmul(T[n0,o], pmul(T[-o,o], T[-o/2,o])); u4 = sh(p3, k); a = k^3*(6k^2-15k+10); nu7 = Ev(k,7)-a*Ev(o,7); F = Jp(u4); nu8 = Ev(x8,7)-ev(F,x8)/ev(F,o)*Ev(o,7)
    f1 = F; w = sh(u4, x8); r = begin; B = ker([nu7, nu8], 5); M = hcat(nrm(pad(f1,6)), nrm(pad(w,6))); b = argmax([ (v = val.(B[i]); norm(v-val.(M)*(val.(M)\v))) for i in 1:3]); B[b]; end
    n9, e = kill([f1, T[0;f1], Jp(f1), sh(w,x9), sh(r,x9), Jp(r)], 6); append!(res, e); f2 = ap(n9,w)*pad(r,6)-ap(n9,r)*pad(w,6); f2 = nrm(f2)
    n10, e = kill([Jp(f1), sh(f1,x10), Jp(f2), sh(f2,x10), w], 6)
    U = ker([n9, n10], 6); n11, e = kill([[Jp(g) for g in U]; [sh(g,x11) for g in U]], 7); append!(res, e)
    fx(nu) = T[0; nu]          # polynomial with ap(nu, .) != 0, orthogonal complement as normalization
    U = ker([n9, n10, n11], 6); n12, e = kill([[Jp(g) for g in U]; [sh(g,x12) for g in U]; [fx(n11)]], 7); append!(res, e)
    U = ker([n9, n10, n11, n12], 6); n13, e = kill([[Jp(g) for g in U]; [sh(g,x13) for g in U]; [fx(n11), fx(n12)]], 7)
    u = ker([n9, n10, n11, n12, n13], 6)[1]; U7 = ker([n11, n12, n13], 7)
    (nu7=nu7, nu8=nu8, n9=n9, n10=n10, n11=n11, n12=n12, n13=n13, u=u, U7=U7, res=res)
end
function eqleft(z::Vector{T}) where T
    S = leftspaces(z); x = z[8]; H = Jp(S.u); D = x^3; T[S.res; ev(H,x)/x^2; ev(Jp(H),x)/D; [ev(Jp(f),x)/x^2 for f in S.U7]]
end
if abspath(PROGRAM_FILE) == @__FILE__
    sd, sec, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; Random.seed!(sd); t0 = time(); n = 0; ng = 0; hist = Dict{String,Int}()
    while time()-t0 < sec
        global n += 1; z = 2.6*rand(8).-0.8; q = try newt(eqleft, z; rk=6, mx=0.3) catch e; e isa SingularException ? nothing : rethrow() end; (q === nothing || q[2] > 1e-9) && continue
        z, c, s = q; nd = [0; 1/2; 1; z[1:7]]; g = minimum(abs(nd[i]-nd[j]) for i in 2:10 for j in 1:i-1); gx = minimum(abs.(z[8].-nd)); n < 20000 && ng < 25 && println("zero ", round.(z, digits=4), " gap ", round(g, sigdigits=2), " gap x1 ", round(gx, sigdigits=2), " res ", round(norm(eqleft(z)), sigdigits=2), " sv ", round.(s, sigdigits=2)); (g > 1e-3 && gx > 1e-3 && maximum(abs.(z)) < 20) || continue
        global ng += 1; open(out, "a") do io; println(io, join(z, " ")); end
    end
    println("starts ", n, " kept ", ng)
end
