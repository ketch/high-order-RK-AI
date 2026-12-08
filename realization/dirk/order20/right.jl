# Right end (variable s = 1-t): ten general stages, 11', 12', 13' of order 8, 14' .. 17' of order 9 (NOTES.md, Section 3).
@isdefined(live) || include("fullS.jl")
"13': order 8, diagonal entry k, node x; one equation.  V7 = V(7) after 12' (3-dimensional)"
function stage13(n11, n12, n9, n10, k, x)
    V = ker([n9,n10,n11,n12],7); A = normcols([shift(JJ(V),V,k) shift(TT(V),V,x)]); n = compl([n11 n12 A[:,1:5]])[:,1]; n, dot(n,A[:,6])
end
const FIX = (a = [sin(1.7i+.3) for i in 1:10]; b = [cos(2.9i-.2) for i in 1:10]; (a/norm(a),b/norm(b)))
"w (19) = e (10) | k13,x13 | x14 | x15 | k16,x16 | k17,x17,s17  (14', 15' explicit); k3', k4' do not enter.  Returns functionals (on tP_8 for order 9), nodes, diagonal entries, residuals (4)"
function right17(w::AbstractVector{S}; k3=S(.1), k4=S(.15), up=17) where S
    nu,x,k,E = first8([w[1:2];k3;k4;w[3:7]]); gen910!(nu,x,k,E,w[8],w[9],w[10]); R = right12U(ker(nu[7:10],6)); n11 = R.P[:,1]; n12 = R.P[:,2]; o = zero(S)
    n13,e = stage13(n11,n12,nu[9],nu[10],w[11],w[12]); push!(E,e); r8 = [n11,n12,n13]; r7 = [nu[9],nu[10],r8...]; N9 = Vector{S}[]
    for (i,xx) in ((14,w[13]),(15,w[14]))            # explicit: J V(8) and (s-x) H, V(8) = J V(7) + H
        up<i && break
        V8 = ker([r8;N9],8); V7 = ker([r7;N9],7); H = V8*compl(V8'*normcols(JJ(V7))); push!(N9, compl(hcat(N9...,normcols(JJ(V8)),normcols(shift(TT(H),H,xx))))[:,1])
    end
    up>15 && (V8 = ker([r8;N9],8); push!(N9, compl(hcat(N9...,normcols(shift(JJ(V8),V8,w[15])),normcols(shift(TT(V8),V8,w[16]))))[:,1]))
    up>16 && (V8 = ker([r8;N9],8); r = cos(w[19])*FIX[1][1:9]+sin(w[19])*FIX[2][1:9]; push!(N9, compl(hcat(N9...,normcols(shift(JJ(V8),V8,w[17])),normcols(shift(TT(V8),V8,w[18])),r))[:,1]))
    (nu=nu, x=x, k=k, E=E, R=R, n13=n13, N9=N9)
end
