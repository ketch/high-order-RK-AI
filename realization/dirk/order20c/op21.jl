# op21.jl : middle block of order 21 as a problem for two 5 x 5 matrices (NOTES.md, Section 4).
# Left middle stages: nodes y (5), block a (strictly lower entries, 10 numbers; the diagonal follows from one linear equation per stage).  They give the rows nu_k on tP_9 and W5 = their common kernel.
# Right middle stages: A_R, T_R on W5 from V(9) (dimension 5: 45 stages); they must be triangular in the eigenbasis of T_R.
@isdefined(tableauM) || include("tab21.jl")
"rows nu (10 x 5) with nu_k(pq) = q(y_k), nu_k(J(pq)) = sum_(j<=k) a_kj q(y_j); diagonal entries"
function rowsA(x, y, a::AbstractVector{S}) where S
    u = [x;y]; g = polyN(x); raw = Vector{S}[]; for k in 0:5; v = tophi(g); push!(raw,[v;zeros(S,max(0,10-length(v)))][1:10]); k<5 && (g = mulp(g,[-y[k+1],one(S)])); end
    B = hcat(raw...,[Jv(q[1:9])[1:10] for q in raw[1:5]]...); sc = [sqrt(sum(abs2,B[:,j])) for j in 1:11]; B = B./sc'; om = [prod(y[k]-y[i] for i in 1:j;init=one(S)) for k in 1:5, j in 0:5]          # om[k,j+1] = omega_j(y_k)
    z = lsqv(hcat(B[:,1:5],B[:,7:11]),B[:,6]); nv = [z[1:5];-one(S);z[6:10]]; al = nv./sc; hh = om[:,1:5]*al[7:11]; be = om*al[1:6]; A = zeros(S,5,5); i = 0
    for k in 1:5; s = be[k]; for j in 1:k-1; i += 1; A[k,j] = a[i]; s += a[i]*hh[j]; end; A[k,k] = -s/hh[k]; end
    V = hcat(om,A*om[:,1:5])./sc'; N = lsq(Matrix(B'),Matrix(V')); (N=N, A=A)
end
"data of the right end: pairings with V(9), J V(9), t V(9)"
function dataX(X::AbstractMatrix{S}) where S; n = size(X,2); E = [sg(9).*X;zeros(S,1,n)]; (E=E, J=sg(10).*JJ(X), T=E-sg(10).*TT(X)); end
XV(R) = ker(R.N9,9)
"A_R, T_R in an orthonormal basis of W5 (45 stages)"
function pairR(N, D); W = compl(normcols(N)); G = D.E'*W; (W=W, A=lsq(G,D.J'*W), T=lsq(G,D.T'*W)); end
vals(M) = map(x->Float64(ForwardDiff.value(x)),M)
"A_R in the eigenbasis of T_R (double precision start, then corrected: quadratic convergence, also for dual parts); nothing if the eigenvalues are not real and distinct"
function eigb(A, T::AbstractMatrix{S}) where S
    F = eigen(vals(T)); (eltype(F.values)<:Real) || return nothing; E = S.(F.vectors); n = basetype(S)==Float64 ? 1 : basetype(S)==BigFloat ? 7 : 3; l = S.(F.values)
    for _ in 1:n; T2 = lsq(E,T*E); Z = [i==j ? zero(S) : T2[i,j]/(T2[j,j]-T2[i,i]) for i in 1:5, j in 1:5]; l = [T2[i,i] for i in 1:5]; E = E+E*Z; end
    if S!=basetype(S); T2 = lsq(E,T*E); l = [T2[i,i] for i in 1:5]; end
    (l=l, A=lsq(E,A*E), E=E)
end
"residual: entries of A_R that must vanish for the order o of the eigenvalues (o[1]: last stage), a_ii = 0 for i = ex"
resO(M, o, ex) = [[M.A[o[i],o[j]] for j in 1:5 for i in j+1:5];M.A[o[ex],o[ex]]]
"44 stages: V(9) has dimension 6, so t W5 and J W5 (modulo its annihilator) must lie in W5: ten numbers m"
function pairR6(N, D); W = compl(normcols(N)); G = D.E'*W; c = compl(G)[:,1]; JW = D.J'*W; TW = D.T'*W; (W=W, A=lsq(G,JW), T=lsq(G,TW), m=[vec(c'*JW);vec(c'*TW)]); end
"V(9) from V(8) (8 x 2)"
X6(V8::AbstractMatrix{S}) where S = orth(hcat([V8;zeros(S,1,2)],TT(V8),JJ(V8)))
"z (35) = V8 (16) | x (4) | y (5) | a (10); numbers: 10 + 10 + 2 (explicit right stages e1, e2) + 1 (left stage exl explicit); rank 19 by count"
function g44(z, o, e1, e2, exl); L = rowsA(z[17:20],z[21:25],z[26:35]); p = pairR6(L.N,dataX(X6(orth(reshape(z[1:16],8,2))))); M = eigb(p.A,p.T); M===nothing ? nothing : [p.m;resO(M,o,e1);M.A[o[e2],o[e2]];L.A[exl,exl]]; end
"right part (input of live21) from the left rows: w: right end (19 numbers for 45 stages, 16 for 44), o: order of the right nodes"
function rightO(w::AbstractVector{S}, x, y, a, o; k34=(S(.1),S(.15))) where S
    z0 = zero(S); n16 = length(w)==16; R = n16 ? right17([w;z0;z0;z0];up=16,k3=k34[1],k4=k34[2]) : right17(w;k3=k34[1],k4=k34[2]); L = rowsA(x,y,a); p = (n16 ? pairR6 : pairR)(L.N,dataX(XV(R))); M = eigb(p.A,p.T); M===nothing && throw(DomainError(0,"complex nodes")); l = [sg(10).*unit(p.W*M.E[:,i]) for i in o]
    (n16 ? right21(R,w[[12,13,14,16]],S[w[11],z0,z0,w[15]],l,[1-M.l[i] for i in o],S[M.A[i,i] for i in o],[x;y]) : right21(R,w[[12,13,14,16,18]],S[w[11],z0,z0,w[15],w[17]],l,[1-M.l[i] for i in o],S[M.A[i,i] for i in o],[x;y]))
end
"ten independent numbers for 45 stages and ex = 1: A_R l_1 = 0 without the entry of l_2 (it follows from v R = 0, v = V(8)), and the six other entries"
res1(M, o) = [M.A[o[1],o[1]];M.A[o[3],o[1]];M.A[o[4],o[1]];M.A[o[5],o[1]];[M.A[o[i],o[j]] for j in 2:5 for i in j+1:5]]
jac(f, q) = try; ForwardDiff.jacobian(f,q); catch e; e isa DimensionMismatch || rethrow(); nothing; end          # f may return nothing (complex nodes)
"Newton's method for an underdetermined regular system in double precision; steps accepted by the simplified correction (see natN.jl)"
function natF(f, q; maxit=80, smax=.3, tol=1e-11, cmax=1e6, big=50., rk=0)
    r = f(q); r===nothing && return q,Inf,0; la = 1.; nc = Inf
    for it in 1:maxit
        J = jac(f,q); (J!==nothing && all(isfinite,J)) || return q,Inf,it; sc = [1/norm(J[i,:]) for i in axes(J,1)]; F = svd(sc.*J); k = rk==0 ? length(F.S) : rk; P(r) = -F.V[:,1:k]*((F.U[:,1:k]'*(sc.*r))./F.S[1:k]); c = P(r); nc = norm(c); nc<tol && return q,nc,it; (isfinite(nc) && nc<cmax) || return q,nc,it; la = min(1.,la,smax/nc); st = false
        while la*nc>1e-13 && la>1e-4*min(1,smax/nc)
            q2 = q+la*c; r2 = maximum(abs,q2)<big ? f(q2) : nothing; if r2!==nothing && all(isfinite,r2); c2 = P(r2); if norm(c2)<(1-la/4)*nc; q = q2; r = r2; st = true; d = norm(c2+(la-1)*c); la = min(1.,la*clamp(nc*la/(2d+1e-300),.5,4.)); break; end; end
            la /= 2.5
        end
        st || return q,nc,it
    end
    q,nc,maxit
end
