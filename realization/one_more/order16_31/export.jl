# export.jl LINFILE OUT: constants of the level form (lev.jl) for every linear solution, 36 digits; T_1, T_2 replaced by an orthonormal basis (int_0^1 T_p T_q dt), rotated so that t_2 = 0 at stage 16'
include("lev.jl"); setprecision(BigFloat, 300); io = open(ARGS[2], "w"); L = readl(ARGS[1]); println(io, length(L))
intg(f) = sum(f[i]/i for i in eachindex(f)); fm(x) = @sprintf("%.36e", x)
for (i, (cs, v)) in enumerate(L)
    G, e1, e2 = setup(v, cs); max(e1, e2) < 1e-60 || error("consistency $e1 $e2"); ip(f, g) = intg(pmul(f, g)); a = 1/sqrt(ip(G.TP[1], G.TP[1])); t1 = a*G.TP[1]; b = ip(t1, G.TP[2]); t2 = G.TP[2]-b*t1; d = 1/sqrt(ip(t2, t2)); t2 *= d
    Tm = [a 0; -d*b*a d]; ho = copy(G.ho); ho[2:3,:] = Tm*G.ho[2:3,:]; te(j) = (y = 1-G.c*G.sE[j]; [ev(t, y) for t in (t1, t2)]-ev(G.P0, y)/ho[1,5+j]*ho[2:3,5+j])
    u = te(2); u /= sqrt(u[1]^2+u[2]^2); Ro = [u[1] u[2]; -u[2] u[1]]; Tm = Ro*Tm; ho[2:3,:] = Ro*ho[2:3,:]; t1, t2 = Ro[1,1]*t1+Ro[1,2]*t2, Ro[2,1]*t1+Ro[2,2]*t2; println("t at 15', 16', 17' ", [round.(Float64.(te(j)), sigdigits=3) for j in 1:3], " row Pi0 ", round.(Float64.(ho[1,:]), sigdigits=3)); m1(f, g) = (h = pmul(f, g); intg([0;h])-(1-G.c)*intg(h));
    q = BigFloat[G.c; G.D; G.P0; t1; t2; G.rel; vec(permutedims(G.Kd)); G.al; G.sE; vec(permutedims(G.KE)); G.fE; vec(permutedims(ho)); m1(t1,t1); m1(t1,t2); m1(t2,t2); vec(permutedims(Tm)); G.nd]
    println(io, length(q), " ", join(fm.(q), " ")); println(i, " consistency ", e1, " ", e2, " T ", Float64.(Tm))
end
close(io)
