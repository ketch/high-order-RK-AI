# lev44.jl : middle block of order 21 with 44 stages by levels (NOTES.md, Section 5).  X = V(9) after 16' (dimension 6), V(8) of dimension 2; l_1, l_2 explicit.
# Order 22 with 48 stages (NOTES.md, Section 7): the same system with five live nodes (nx = 5; then x has five entries and all later positions move by one).
# Variables q = x (4) | w (16) | level 1: c1, y1 | level 2: c2, y2 | level k = 3, 4, 5: ck, ak, yk.   LV[k]: number of variables after level k.  Equations: R.E (4) | 2 | 3 | 4 | 4 | 4
@isdefined(nlev) || include("lev21.jl")
const LV = [22,24,27,30,33]; const EQ = [6,9,13,17,21]
"numbers for the levels 1..K; full: all data"
function G44(q::AbstractVector{S}, K; full=false, nx=4) where S
    x = q[1:nx]; o = zero(S); R = right17([q[nx+1:nx+16];o;o;o];up=16); X = ker(R.N9,9); V8 = V8of(R); out = S[R.E...]; M = Vector{S}[]; N = Vector{S}[]; Lp = Vector{S}[]; y = S[]; i = nx+16; cs = Vector{S}[]; sn = [S(isodd(j) ? 1 : -1) for j in 1:10]
    for k in 1:K
        V = kerin(X,M); ns = [sn.*v for v in N]; m = S[]
        if k<=2
            v8 = kerin(V8,M); H = V*compl(V'*normcols(JJ(v8))); G = normcols(hcat(M...,JJ(V),shift(TT(H),H,q[i+1]))); m = compl(G[:,1:9])[:,1]; push!(out,dot(m,G[:,10])); for v in ns; push!(out,dot(m,v)); end; push!(cs,S[q[i+1],o])
        else
            G = normcols(hcat(M...,ns...,shift(JJ(V),V,q[i+2]),shift(TT(V),V,q[i+1]))); m = compl(G[:,1:9])[:,1]; for j in 10:size(G,2); push!(out,dot(m,G[:,j])); end; push!(cs,S[q[i+1],q[i+2]]); i += 1
        end
        yk = q[i+2]; i += 2; push!(y,yk); n = nlev(x,y,N,Lp); push!(out,dot(n,sn.*m)); push!(M,m); push!(N,n); push!(Lp,sn.*m)
    end
    full ? (res=out, R=R, N=N, M=M, y=y, c=cs, x=x) : out
end
"diagonal entry of the k-th left middle stage: n_k(J p_(k-1)) / n_k(p_(k-1))"
function diagk(D, k); g = polyN([D.x;D.y[1:k-1]]); p = pad10(tophi(g)); dot(D.N[k],Jv(p)[1:10])/dot(D.N[k],p); end
"levels 1..k with the left middle stage exl explicit (one number more if k >= exl > 0); at level 5 one of the 22 numbers is dependent (NOTES.md, Section 4 (b))"
G44x(q, k, exl; nx=4) = (D = G44(q,k;full=true,nx=nx); (exl>0 && k>=exl) ? [D.res;diagk(D,exl)] : D.res)
