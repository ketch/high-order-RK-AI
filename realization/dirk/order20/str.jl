# Structured live system (NOTES.md, Section 4).  L = p P_4, p = t prod(t-x_i); d = 8 (order 19) or 9 (order 20): polynomials modulo phi_{d+1}, phi_{d+2}, ...
# Q = {q in P_4 : J(pq) = element of p P_5 modulo phi_{d+1}..phi_10}; nodes y_5, .., y_1 (from left to right); (J f)(y_i) = sum_{j>=i} a_ij f(y_j) on Q.
@isdefined(rvis) || include("vis.jl")
ortho(A) = compl(compl(A))
"basis of p P_4 in phi coordinates (9 x 5), well conditioned: polynomials in tP_8 that vanish at x_1..x_4"
Lbas(x) = compl(hc([evp(a,9) for a in x]))
"nodes x (4), y (5), free parameters s (d = 8: 3, d = 9: 6) -> residuals (d = 8: 3, d = 9: 1), k_1..k_5, M (d x (d-5))"
function strM(x::AbstractVector{S}, y, s, d) where S
    Lb = Lbas(x); JL = JJ(Lb); m = 10-d; Ex = hc([evp(a,10) for a in x]); C = [Ex'*JL  -Ex'[:,d+1:10]]; Nu = compl(Matrix(C')); nq = size(Nu,2)          # (q, al): J(Lb q) - sum al phi vanishes at x
    Qc = Nu[1:5,:]; Ey = hc([evp(a,10) for a in y]); Fy = Ey'[:,1:9]*Lb; R = Ey'*JL*Qc-Ey'[:,d+1:10]*Nu[6:end,:]; P = Fy*Qc                                      # values at y_i (rows) of the nq elements
    sc = [sqrt(sum(abs2,Fy[i,:])) for i in 1:5]; P = P./sc; R = R./sc; A = zeros(S,5,5); res = S[]; l = 0                                     # scaled values f(y_i)/sc_i
    for i in 5:-1:1
        av = collect(i:5); E = Matrix(P[av,:]'); r = R[i,:]; na = length(av)
        if na<nq; c = lsqv(E,r); A[i,av] = c; res = [res; compl(E)'*r/sqrt(sum(abs2,E[:,1]))]
        elseif na==nq; A[i,av] = lsqv(E,r)
        else; B0 = Matrix(E'); G = ortho(B0); c = G*lsqv(Matrix(G'*B0)', r); Nn = FIXM[1:na,1:na-nq]; Nn = Nn-G*(G'*Nn); A[i,av] = c+Nn*s[l+1:l+na-nq]; l += na-nq; end
    end
    # f in L -> J f - (element of L with values A f(y)): first d coordinates; M = span with p_0
    Fs = Fy./sc; jm = lsq(Fs, A*Fs); D = JL[1:d,:]-[Lb; zeros(S,1,5)][1:d,:]*jm; Qp = compl(Qc); p0 = chainp(x,y,d)[1][1:d]; M = hcat(normcols(D*Qp),unit(p0)); (res=res, k=[A[i,i] for i in 1:5], M=M, A=A, chk=D*Qc)
end
const FIXM = [sin(2.3i+1.1j*j+.4) for i in 1:5, j in 1:5]
"order 19: rank of N3+JN3+tN3 in seven coordinates is 5 (8 numbers)"
function rt19(M::AbstractMatrix{S}) where S
    M = orth(M); M7 = M[1:7,:]; JN = normcols(Jmat(S)[1:7,1:8]*M); TN = normcols(Tmat(S)[1:7,1:8]*M); F = hcat(M7,JN[:,1],JN[:,2]); Q = compl(F); [vec(Q'*JN[:,3]);vec(Q'*TN)]
end
"order 19: v (12) = x, y, s (3)"
s19(v; EX=Int[]) = (a = strM(v[1:4],v[5:9],v[10:12],8); [a.res;rt19(a.M);a.k[EX]])
"two-sided systems: M from the left nodes = M from the right end.  d = 9 (order 20): u (30) = x, y, s (6), r (15); d = 8 (order 19): u (20) = x, y, s (3), r (8)"
function two(u, d; EX=Int[])
    ns = d==8 ? 3 : 6; a = strM(u[1:4],u[5:9],u[10:9+ns],d); R = rvis(u[10+ns:end];up=d==8 ? 13 : 17); Mr = d==8 ? hcat([sg(8).*q for q in R.r8]...) : hcat([sg(9).*q for q in R.N9]...); [a.res;R.E;vec(compl(a.M)'*Mr);a.k[EX]]
end
