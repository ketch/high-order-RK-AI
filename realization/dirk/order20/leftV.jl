# Left end of type T': stages 2..10 of leftT.jl (m supported on 2,3,4,6), 11..14 of order 8 (all with weight 0), then four live stages 15..18 of order 9, functionals = evaluations at x_1..x_4 (NOTES.md, Section 2).
# h (18) = g (6) = a,c7,c8,c9,k10,c10 | k13,x13 | k14,x14 | x1..x4 | k15..k18
@isdefined(right17) || include("right.jl"); @isdefined(gp) || include("leftT.jl")
"functionals of stages 1..14; residuals E (E6, E9, E10, E13); X = right12U data"
function zeroV(h::AbstractVector{S}; k3=S(.1), k4=S(.15)) where S
    p = gp(h[1:6];k3=k3,k4=k4); nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6)); n11 = R.P[:,1]; n12 = R.P[:,2]; n13,e = stage13(n11,n12,nu[9],nu[10],h[7],h[8]); push!(E,e)
    V = ker([nu[9],nu[10],n11,n12,n13],7); n14 = compl(hcat(n11,n12,n13,normcols(shift(JJ(V),V,h[9])),normcols(shift(TT(V),V,h[10]))))[:,1]; (nu=nu, x=x, k=k, E=E, R=R, n13=n13, n14=n14)
end
"defl: divide out the trivial zeros x_j = 0 or x_i with k = 0.  All conditions: E (4) and 4+3+2+1 numbers for the live stages"
function resV(h::AbstractVector{S}; defl=false) where S
    Z = zeroV(h); rows = [Z.R.P[:,1],Z.R.P[:,2],Z.n13,Z.n14]; l2 = .04*sum(abs2,h[11:14])/4; a = h[7]^2+h[8]^2; out = defl ? [Z.E[1:3]; Z.E[4]*sqrt((a+l2)/a)] : Z.E
    for j in 1:4; U = ker(rows,8); e = evp(h[10+j],9); e /= sqrt(sum(abs2,e)); d = one(S); defl && (for x in [zero(S);h[11:9+j]]; a = (h[10+j]-x)^2+h[14+j]^2; d *= sqrt((a+l2)/a); end); out = [out; d*(shift(JJ(U),U,h[14+j])'*e)]; push!(rows,e[1:8]); end
    out
end
nodesV(h) = (Z = zeroV(h); M = Z.R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (d, [Z.x;t+sqrt(max(d,0));t-sqrt(max(d,0));h[8];h[10];h[11:14]]))
