# left half of type (9,1) with Lemma A, A included.  Stage order: 1..7, I_x (8), x (9, live), zeta1 (10), zeta2 (11, node w1), w1, w2, w3 (12..14, live), further live stages
include("o91.jl")
"functional on P_n (values on 1, t, ..) that kills `kill` and has the values `fixed` on some monomials"
function functional(kill::Vector{Vector{T}}, fixed, n) where T
    fr = [k for k in 1:n if !(k in first.(fixed))]; length(fr) == length(kill) || error("count"); at(f, k) = k+1 <= length(f) ? f[k+1] : zero(T)
    M = T[at(f, k) for f in kill, k in fr]; b = reshape(T[-sum((at(f, k)*T(v) for (k, v) in fixed), init=zero(T)) for f in kill], :, 1); s = gsolve(M, b); nu = zeros(T, TOPK+1); for (k, v) in fixed; nu[k+1] = v; end; for (i, k) in enumerate(fr); nu[k+1] = s[i]; end; nu
end
function lefthalf91(u::Vector{T}, al::T) where T
    x, xi, z1, W1, w3 = u[1:5]; nod, t, O = left91(u); o = one(T); z = zero(T); d = o; k = O.k
    # units of d
    H = Half{T}(T[z,al*d,d/2,d,d], [99,4,3], [T[o,z,z,z,z], T[z,z,z,z,o], T[d/6,z,2d/3,d/6,z]], [T[q == 0 ? o : z for q in 0:TOPK], Ev(d), Iv(d)], [T[], T[al*d], T[d/2-d/(8al), d/(8al)], T[d+d/(2al)-2d, -d/(2al), 2d], T[d/6,z,2d/3,d/6]], 0.0); rs = Float64[]; chk!(a...) = (H.res = 0.; add!(H, a..., true); push!(rs, H.res))
    chk!(4, k, Dv(d,1)+(d-k)/k*D0(T,1)); chk!(5, k, Ev(k)-O.a*Ev(d)); q = T[z,-d,o]; u4 = pmul(T[-k,o], pmul(q, T[-d,2])); Ix = Iv(xi); ap(nu, f) = sum(nu[i]*f[i] for i in eachindex(f)); h8 = ap(Ix, T[z;u4])/ap(Ix, u4); chk!(5, h8, Ix)
    chk!(6, xi, Ev(xi)); g = [der1(pmul(O.Q, p)) for p in (O.Pb, O.Ph)]; ze1 = functional(vcat([Jp(f) for f in g], [sh(f, z1) for f in g]), [(1,o),(6,z)], 6); chk!(6, z1, ze1)
    H0 = pmul(O.Q, O.Cu); Ps = O.Psi; D1 = pad(Ps, 7); D2 = pad(der1(sh(Ps, W1)), 7); D3 = pad(der1(H0), 7)+O.ka*pad(der1(Ps), 7); ze2 = functional([D1, D2, D3], [(1,o),(2,z),(6,z)], 6); chk!(6, W1, ze2); zr = [8, 9] .- 0
    sd = x/xi; for i in 2:length(nod); chk!(7, nod[i]/sd, Ev(nod[i]/sd)-t[i]*Ev(xi)); end
    H, rs, nod, t, sd
end
