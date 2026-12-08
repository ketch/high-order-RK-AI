# Linear problem for (18,32), type S (NOTES.md, Section 3), in terms of polynomials in t.  Coordinates of base.jl (phi_k), "order j functional of a right row" = B(g,.) with g = first j coordinates.
# Unknowns v (62): x1..x4 | q (3) | P (8x2) | g (8) | l1..l4 in L (5x4) | k13,y13,k1,y1,..,k4,y4 (rest)
@isdefined(polyroots) || include("halves.jl"); @isdefined(proj) || include("walk.jl"); @isdefined(tophi) || include("poly16.jl")
orth(A) = compl(compl(normcols(A)))
tr_(v,n) = v[1:n,:]
pad(v::AbstractVector{S}, n) where S = [v; zeros(S,n-length(v))]
"coefficients of t prod(t-x_i) q(t), q coefficients of 1,t,t^2 (list starts with the coefficient of t)"
function polyN(x::AbstractVector{S}) where S; g = S[one(S)]; for a in x; g = mulp(g,[-a,one(S)]); end; g; end
"L = U_8 of the left part: t N P_3 and F = J(t N q)"
function leftL(x::AbstractVector{S}, q) where S
    Nn = polyN(x); col(h) = unit(pad(tophi(mulp(Nn,h)),8)); o = zero(S); e = one(S); p = tophi(mulp(Nn,collect(q))); F = Jv(p)
    h(i) = tophi(mulp(Nn, S[j==i ? e : o for j in 0:i])); L = orth(hcat([pad(h(i),8) for i in 0:3]..., F)); (L=L, p=p, F=F)
end
const NV = 4+3+16+8+20+10
function parts(v); i = 0; nx(n) = (r = v[i+1:i+n]; i += n; r); (x=nx(4), q=nx(3), P=reshape(nx(16),8,2), g=nx(8), l=reshape(nx(20),5,4), ky=nx(10)); end
function resid18(v::AbstractVector{S}) where S
    V = parts(v); L = leftL(V.x,unit(V.q)).L; P = orth(V.P); g = unit(V.g); Jm = Jmat(S); Tm = Tmat(S); out = S[]
    P7 = P[1:7,:]; Q = compl([P7 (Jm[1:7,1:8]*P)]); J7(u) = Jm[1:7,1:8]*u; T7(u) = Tm[1:7,1:8]*u; append!(out, vec(Q'*T7(P))); g = unit(g-P*(P'*g))
    append!(out, Q'*(J7(g)-V.ky[1]*g[1:7])); append!(out, Q'*(T7(g)-V.ky[2]*g[1:7])); J8 = Jm[1:8,1:8]; T8 = Tm[1:8,1:8]; M = [P g]
    for i in 1:4
        l = L*V.l[:,i]; QQ = compl(M); r = QQ'*l; n = sqrt(sum(abs2,r)); append!(out, (QQ'*(J8*l)-V.ky[1+2i]*r)/n); append!(out, (QQ'*(T8*l)-V.ky[2+2i]*r)/n); M = [M l/sqrt(sum(abs2,l))]
    end
    out
end
"last pair k5, y5"
function last5(v); V = parts(v); L = leftL(V.x,unit(V.q)).L; M = hcat(orth(V.P),V.g,L*V.l); n = compl(M)[:,1]; l = L*compl(orth(V.l))[:,1]; dot(n,Jmat(Float64)[1:8,1:8]*l)/dot(n,l), dot(n,Tmat(Float64)[1:8,1:8]*l)/dot(n,l); end
