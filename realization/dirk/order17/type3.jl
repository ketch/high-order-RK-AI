# Branch 1 with stages 14, 15, 16 explicit, free nodes, functionals that vanish on F, tF, JF (F = Jp, p = t prod(t-c_i), i = 9..13):
# U8(16) = <F,tF,JF>.  q (11): c9..c13 | r (6).  P0 = functionals of 11', 12'; stage 17 = 13'.
@isdefined(x2mat) || include("x3.jl"); @isdefined(proj) || include("walk.jl")
function leftF(c::AbstractVector{S}) where S
    p = unit(pk(c)); F = unit(Jv(p)); A,B = resid(c[1:4],S[one(S)]); t = [dot(evp(x,7),F) for x in c]; (E=S[dot(unit(A),unit(t[1:4]))], F=F, U8=orth([[F;zero(S)] unit(Tv(F)) unit(Jv(F))]), t=t)
end
s6(q) = (L = leftF(q[1:5]); R = right12(q[6:11]); [L.E;vec(compl(L.U8)'*(sg(8).*R.P))])
"stage 17: g = complement of P0 in <F,tF,JF>; k, x (variable s) and the residuals of nu(Jv) = k nu(v), nu(sv) = x nu(v) on V(7)"
function st17(L, R); g = L.U8*compl(orth(L.U8'*(sg(8).*R.P))); n = sg(8).*g[:,1]; a = R.V'*n[1:7]; b = JJ(R.V)'*n; c = TT(R.V)'*n; k = dot(a,b)/dot(a,a); x = dot(a,c)/dot(a,a); k, x, [b-k*a;c-x*a]/sqrt(sum(abs2,a)), n; end
"c (5), a (6): e, sum a_i w_i F = 0 on tP_6 for w = 1, t, J, t^2, tJ, J^2, |a| = 1"
function sixF(F::AbstractVector{S}) where S; tF = Tv(F); JF = Jv(F); hc([unit(v[1:7]) for v in (F,tF,JF,Tv(tF),Tv(JF),Jv(JF))]); end
s7(q) = (L = leftF(q[1:5]); a = q[6:11]; [L.E; sixF(L.F)*a; sum(abs2,a)-1])
"planes P0 = {x : w x = 0} in <F,tF,JF> with t P0 in P0 + J P0 modulo N; unknown w (3), |w| = 1"
function planes(F, rng; tries=40)
    tF = Tv(F); JF = Jv(F); s = [1/norm(F),1/norm(tF),1/norm(JF)]; I3 = hc([s[1]*F,s[2]*tF[1:7],s[3]*JF[1:7]]); T3 = hc([s[1]*tF[1:7],s[2]*Tv(tF)[1:7],s[3]*Tv(JF)[1:7]]); J3 = hc([s[1]*JF[1:7],s[2]*Jv(tF)[1:7],s[3]*Jv(JF)[1:7]])
    Y = svd([I3 T3 J3]).U[:,1:5]; i3 = Y'*I3; t3 = Y'*T3; j3 = Y'*J3
    f(w) = (P = compl(reshape(w,3,1)); n = compl(normcols([i3*P j3*P]))[:,1]; [(t3*P)'*n; sum(abs2,w)-1]); out = Vector{Float64}[]
    for _ in 1:tries; w = unit(randn(rng,3)); a = trycatch(()->lm(f,w;maxit=60)); a===nothing && continue; w,r,_ = a; r<1e-11 || continue; any(min(norm(w-o),norm(w+o))<1e-5 for o in out) || push!(out,w); end
    out, i3, t3, j3, s
end
"relation coefficients in unnormalized form from the coefficients a of sixF"
function rel6(F::AbstractVector{S}, a) where S; tF = Tv(F); JF = Jv(F); [a[i]/norm(v[1:7]) for (i,v) in enumerate((F,tF,JF,Tv(tF),Tv(JF),Jv(JF)))]; end
"type E: q (12) = c9..c13, a (6), node al"
function s8(q); L = leftF(q[1:5]); a = q[6:11]; r = rel6(L.F,a); r = r/sqrt(sum(abs2,r[[1,2,4]])); z = q[12]; m = sqrt(r[3]^2+r[5]^2); [L.E; sixF(L.F)*a; sum(abs2,a)-1; r[1]+r[2]*z+r[4]*z^2; (r[3]+z*r[5])/m]; end
"V(6) of the ten right stages from P0 = <JF,(t-al)F>: (g',nu') of the right end"
function V6of(F, al); G = Tv(F)-al*[F;0]; JF = Jv(F); V6 = compl(normcols(hc([sg(6).*v[1:6] for v in (JF,G,Jv(JF),Jv(G),Jv(Jv(JF)),Jv(Jv(G)))]))[:,[3,4,5,6]]); V6; end
function gnu(U::AbstractMatrix{S}) where S
    Mo = tab(basetype(S))[5]; A = [JJ(U) TT(U) [U; zeros(S,1,2)]]; F0 = svd(normcols(A)); n = [norm(A[:,i]) for i in 1:6]; w = F0.V[:,6]./n; pp = U*w[1:2]; r = U*w[3:4]; s = -U*w[5:6]; c = lsqv([pp r], s); F = Mo[1:7,1:7]*Jv(pp); [F[2:6]/F[7]; c[2]]
end
"all real completions of c9..c13"
