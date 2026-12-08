# export35.jl LIN OUT: constants of the level form for the 35-stage structure (NOTES.md, Section 3): rows with the functionals B(., h), h = Pi (degree 8, zeros: live left nodes), T_t, T_u (degree 7)
# t: defect of degree 7; F_8 on the live stages = <t, ct, u>; u orthogonal to t, ct in L2(0,1).   LIN: de v[1:13]
(@isdefined NR) || (include("z35.jl"); include("lev17c.jl")); setprecision(BigFloat, 300)
intg(f) = sum(f[i]/i for i in eachindex(f)); fm(x) = @sprintf("%.36e", x); ip(f, g) = intg(pmul(f, g))
function setup35(v::Vector{T}, de) where T
    nod, P, t, = left35(v, de); TP = Tpol(nod, P); c, D, X = v[11:13]; lv = [p for p in 1:4 if p != de]; o = one(T); P0 = T[0,1]; for i in 1:8; i == de && continue; P0 = pmul(T[-nod[i],o], P0); end
    red(f) = (g = f-f[9]*P0; g[1:8]); Tt = red(sum(t[p]*TP[p] for p in lv)); Tc = red(sum(nod[p]*t[p]*TP[p] for p in lv)); e = maximum(abs(ev(Tc, x)-x*ev(Tt, x)) for (i, x) in enumerate(nod) if i != de); Tt /= sqrt(ip(Tt, Tt)); Tc -= ip(Tc, Tt)*Tt; Tc /= sqrt(ip(Tc, Tc)); us = [red(TP[p]) for p in lv]; k = argmax([(u = us[i]/sqrt(ip(us[i], us[i])); Float64(1-ip(u, Tt)^2-ip(u, Tc)^2)) for i in 1:3]); Tu = us[k]; for _ in 1:2; Tu -= ip(Tu, Tt)*Tt; Tu -= ip(Tu, Tc)*Tc; end; Tu /= sqrt(ip(Tu, Tu))
    G, e1, e2 = lvset(TP, P0, [P0, Tt, Tu], c, D, X); G, Tt, Tu, nod, P, max(e1, e2, Float64(e))
end
if abspath(PROGRAM_FILE) == @__FILE__
    L = readlines(ARGS[1]); io = open(ARGS[2], "w"); println(io, length(L))
    for (i, l) in enumerate(L); q = split(l); de = parse(Int, q[1]); v = parse.(BigFloat, q[2:14]); G, Tt, Tu, nod, P, er = setup35(v, de); er < 1e-50 || error("consistency $er at $i"); l1 = BigFloat[1-(1-G.c)-0; 0]; y4 = 1-G.c; lm(f) = [0; f]-y4*[f; 0]; tt = pmul(Tt, Tt); tu = pmul(Tt, Tu)
        m = [intg(tt), intg(lm(tt)), intg(lm(lm(tt))), intg(tu), intg(lm(tu)), intg(pmul(Tu, Tu))]; x = BigFloat[G.c; G.D; G.P0; Tt; Tu; G.rel; vec(permutedims(G.Kd)); G.al; G.sE; vec(permutedims(G.KE)); G.fE; vec(permutedims(G.ho)); m; [nod[j] for j in 1:8 if j != de]]; println(io, length(x), " ", join(fm.(x), " ")); println(i, " consistency ", er, " row Pi ", round.(Float64.(G.ho[1,:]), sigdigits=3), " T_t ", round.(Float64.(G.ho[2,:]), sigdigits=3)); end
    close(io)
end
