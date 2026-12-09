# From a zero of small.jl back to the first ten stages of each end (NOTES.md, Section 4).  All spaces in phi coordinates.
@isdefined(small) || include("small.jl")
"orthonormal basis of the span; rank r given"
orthr(A,r) = svd(A).U[:,1:r]
nul(A,r) = svd(A;full=true).V[:,r+1:end]
"all real (k,x,v) with (J-k)v, (t-x)v in U8, v in tP_6 modulo the plane P; U8 = ker F' (F: 8 x 3)"
function step13(P, F, rng; tries=40)
    Q = compl(orthr(P,2)); B = F'*[Q;zeros(1,5)]; A = F'*JJ(Q); C = F'*TT(Q); sols = Vector{Float64}[]
    f(w) = (v = w[1:5]; k = w[6]; x = w[7]; [A*v-k*(B*v); C*v-x*(B*v); dot(v,v)-1])
    for _ in 1:tries
        w = [unit(randn(rng,5)); .4randn(rng); -.2+1.4rand(rng)]; w,r,_ = lm(f,w;maxit=60,tol=1e-13,stepmax=1.); r<1e-11 || continue
        (abs(w[6])<30 && abs(w[7])<30) || continue
        any(abs(s[6]-w[6])+abs(s[7]-w[7])<1e-6 for s in sols) || push!(sols,w)
    end
    [(k=s[6],x=s[7],v=Q*s[1:5]) for s in sols]
end
"from the plane P = U7(13): list of ends (g, nu, x11, x12, k13, x13), with the singular values used"
function ends(P, x14, rng; info=nothing)
    p8(U) = [U;zeros(1,size(U,2))]; S = svd(normcols([p8(P) JJ(P) TT(P)])); S.S[6]<1e-7*S.S[1] || return []; F = nul(S.U[:,1:5]',5); out = []
    for s in step13(P,F,rng)
        W = orthr([P s.v],3); G = svd(normcols([p8(W) JJ(W) TT(W)])); info !== nothing && push!(info,(:W,G.S[6],G.S[7])); G.S[7]<1e-6 || continue
        Ph = nul(G.U[:,1:6]',6)                                                                 # two functionals on tP_7
        J7 = JJ(Matrix{Float64}(I,7,7)); T7 = TT(Matrix{Float64}(I,7,7)); E7 = p8(Matrix{Float64}(I,7,7))
        D = svd(Ph'*J7;full=true); D.S[2]>1e-7 || continue; U7 = D.V[:,3:7]; C7 = D.V[:,1:2]       # U7(10) = {w : Jw in U8(12)}
        J6 = JJ(Matrix{Float64}(I,6,6)); T6 = TT(Matrix{Float64}(I,6,6)); E6 = [Matrix{Float64}(I,6,6);zeros(1,6)]
        H = svd([C7'*E6;C7'*J6;C7'*T6];full=true); info !== nothing && push!(info,(:U6,H.S[4],H.S[5])); H.S[5]<1e-6 && H.S[4]>1e-7 || continue; U6 = H.V[:,5:6]
        b = U7'*E7'*Ph; a = U7'*T7'*Ph; M = b\a; info !== nothing && push!(info,(:M,norm(b*M-a),0.)); e = eigvals(M); info !== nothing && push!(info,(:x1112,e,s.k,s.x)); all(isreal,e) || continue
        A = [JJ(U6) TT(U6) E6*U6]; w = A[:,1:5]\(-A[:,6]); norm(A*[w;1])<1e-6*norm(w) || continue; w = [w;1.]; pp = U6*w[1:2]; r = U6*w[3:4]; sv = -U6*w[5:6]; c = [pp r]\sv; Mo = tab(Float64)[5]; Fp = Mo[1:7,1:7]*Jv(pp)
        push!(out,[Fp[2:6]/Fp[7]; c[2]; e[1]; e[2]; s.k; s.x; 0.; x14])
    end
    out
end
