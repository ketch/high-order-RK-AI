# 39 stages: node zeros (patY.jl) and real right ends.  V2 = V(8) of the right part after 16' (dimension 2) is given by the node zero; V3 = V(8) after 15' must contain it (10 equations); then k16, x16 are determined.
@isdefined(resY) || include("patY.jl"); @isdefined(V815) || include("match20.jl")
"V2 in the variable s (8 x 2)"
V2of(z) = sg(8).*resY(z;full=true).n
inv22(b) = [b[2,2] -b[1,2]; -b[2,1] b[1,1]]/(b[1,1]*b[2,2]-b[1,2]*b[2,1])
"q (26) = z (12) | w (14: 1'..15'); homotopy: N - (1-s) de lies in V3, N = basis of V2 with C'N = 1.  Rank 7+4+10 = 21"
function H39(q, C, de, s); z = q[1:12]; D = resY(z;full=true); N = sg(8).*D.n; N = N*inv22(C'*N)-(1-s)*de; E,V = V815(q[13:26]); [D.res;E;vec(N-V*(V'*N))]; end
const RG39 = 21
function cont39(q; kw...); C = V2of(q[1:12]); V = V815(q[13:26])[2]; de = C-V*(V'*C); cont((x,s)->H39(x,C,de,s),q,RG39;kw...); end
"k16, x16 from V2 in V3: (J-k)f and (s-x)f lie in <V2, sV2, JV2> for f in V3 outside V2"
function stage16(N, V::AbstractMatrix{S}) where S
    f = (V*compl(V'*N))[:,1]; Y = hcat([N;zeros(S,1,2)],TT(N),JJ(N)); C = compl(normcols(Y)); f9 = [f;zero(S)]; a = C'*f9; j = C'*Jv(f); t = C'*Tv(f); k = dot(a,j)/dot(a,a); x = dot(a,t)/dot(a,a); (k, x, sqrt(sum(abs2,j-k*a)+sum(abs2,t-x*a)), C)
end
