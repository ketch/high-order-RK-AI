# live39.jl: live system of order 18 with 39 stages.  Left live nodes x1..x4 (evaluations, order 8), four middle stages y4, y3, y2, y1 (left to right), right end 1'..17' of type I alpha (visible: c, D, X, ...).
# unknowns: x(4), y3, y4, c, D, y1, q;  y2 and X' = 1-X by formula; q = a_43.  Six independent equations.  NOTES.md, Section 4
isdefined(Main, :pmul) || include("pol.jl")
const GN = let n = 14; b = [k/sqrt(4k^2-1) for k in 1:n-1]; E = eigen(SymTridiagonal(zeros(n), b)); ((E.values.+1)/2, E.vectors[1,:].^2); end          # Gauss nodes and weights on [0,1]
vom(D::T) where T = (e = -12*(D+1); v0 = T[0, 1, 0, e/6, -e/6, e/20]; (v0, Jp(v0)))
tm(f::Vector{T}) where T = T[zero(T); f]
"int_0^1 g(1-t) f(t) dt with g given in the variable s/c"
function BB(g::Vector{T}, f::Vector{T}, c) where T; s = zero(T); for (x, w) in zip(GN...); s += w*ev(g, (1-x)/c)*ev(f, x); end; s; end
l2(f) = (s = zero(eltype(f)); for (x, w) in zip(GN...); s += w*ev(f, x)^2; end; sqrt(s))
ip(f, g) = (s = zero(eltype(f)); for (x, w) in zip(GN...); s += w*ev(f, x)*ev(g, x); end; s)
"Gram-Schmidt in L2(0,1), twice"
function gs(V); Q = typeof(V)(); for f in V; f = f/l2(f); for _ in 1:2, q in Q; f = f-ip(f, q)*q; end; push!(Q, f/l2(f)); end; Q; end
function parts39(u::Vector{T}) where T
    x = u[1:4]; y3, y4, c, D, y1, q = u[5:10]; v0, om = vom(D); o = one(T); p = T[0,o]; for a in x; p = sh(p, a); end; phi(f) = BB(om, f, c)
    p4 = nrm(p); p3 = sh(p4, y4); p2 = sh(p3, y3); J2(f) = Jp(Jp(f)); J3(f) = Jp(J2(f)); y2 = phi(J2(tm(p2)))/phi(J2(p2)); p1 = sh(p2, y2); p0 = sh(p1, y1); sz(f) = l2(f)
    e = T[phi(J3(p2))/sz(J3(p2)), phi(J3(p1))/sz(J3(p1)), phi(J2(tm(p1)))/sz(J2(tm(p1)))]/l2(T[om[i]/c^(i-1) for i in eachindex(om)])
    Xp = phi(Jp(tm(p0)))/phi(Jp(p0)); P = (p1, p2, p3, p4); r2(f) = phi(Jp(Xp*pad(f, length(f)+1)-tm(f))); al = [phi(J2(f)) for f in P]; be = [r2(f) for f in P]; ga = [phi(J3(f)) for f in P]; de = [r2(Jp(f)) for f in P]
    a21 = de[2]/be[1]; a32 = ga[3]/al[2]; a31 = (de[3]-a32*be[2])/be[1]; a43 = q; a42 = (ga[4]-q*al[3])/al[2]; a41 = (de[4]-a42*be[2]-q*be[3])/be[1]; N = 12; pd(f) = pad(f, N)
    V = [pd(p0), pd(Jp(p1)), pd(Jp(p2))-a21*pd(p1), pd(Jp(p3))-a31*pd(p1)-a32*pd(p2), pd(Jp(p4))-a41*pd(p1)-a42*pd(p2)-a43*pd(p3)]; V = gs(V)
    (; V, e, v0, om, c, D, Xp, y2, P, p0, x, y=[y1,y2,y3,y4], q)
end
"5 x 6 matrix of the pairings with om, z om, Jom, z^2 om, v0, z v0, orthonormalized in this order (z = s/c)"
function rows39(G)
    T = eltype(G.e); om, v0, c = G.om, G.v0, G.c; Bs = gs([pad(T[b[i]/c^(i-1) for i in eachindex(b)], 10) for b in (om, tm(om), Jp(om), tm(tm(om)), v0, tm(v0))]); o = one(T)
    T[BB(b, f, o) for f in G.V, b in Bs]
end
function eq39(u::Vector{T}) where T
    G = parts39(u); M = rows39(G); C = M[:,1:3]; R = Matrix(C'*C); pr(v) = v-C*(R\(C'*v)); g = pr(M[:,4]); a, b = pr(M[:,5]), pr(M[:,6]); w = T[a[i]*b[j]-a[j]*b[i] for i in 1:5 for j in 1:i-1]; T[G.e; g; w]
end
function info39(u)
    G = parts39(u); Bs = [G.om, tm(G.om), Jp(G.om), tm(tm(G.om))]; M = [BB(b, f, G.c) for f in G.V, b in Bs]; s = M[:,1:3]\(-M[:,4]); e2, e1, ka = s   # r3 = z^2 om + e1 z om + e2 om + ka Jom
    di = e1^2-4e2; a = di > 0 ? [(-e1+sqrt(di))/2, (-e1-sqrt(di))/2] : [NaN, NaN]; (G=G, a=a, nodes=vcat(0.0, G.x, reverse(G.y), G.Xp, 1 .- G.c*a, 1.0), ka=ka, disc=di)
end
if abspath(PROGRAM_FILE) == @__FILE__
    sd, sec, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; Random.seed!(sd); t0 = time(); n = 0; nz = 0; ng = 0
    while time()-t0 < sec
        global n += 1; u = [1.2*rand(4).-0.1; 1.2*rand(2).-0.1; 0.1+0.8*rand(); 2randn(); 1.2*rand()-0.1; 0.3*randn()]; q = try newt(eq39, u; rk=6, mx=0.3) catch e; e isa SingularException ? nothing : rethrow() end; (q === nothing || q[2] > 1e-9) && continue
        u, c, s = q; global nz += 1; I = info39(u); nd = I.nodes; g = minimum(abs(nd[i]-nd[j]) for i in 2:length(nd) for j in 1:i-1); nz < 30 && println("zero u ", round.(u, digits=3), " nodes ", round.(nd, digits=3), " gap ", round(g, sigdigits=2), " sv ", round.(s, sigdigits=2)); (g > 1e-3 && maximum(abs.(nd)) < 6) || continue
        global ng += 1; open(out, "a") do io; println(io, join(u, " ")); end
    end
    println("starts ", n, " zeros ", nz, " kept ", ng)
end
