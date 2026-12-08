# dimension of the space of triples (M, M_J, M_t) allowed by the linear relations of the two halves
include("../lin16.jl"); using Random
rng = MersenneTwister(5); u() = -.1+1.2rand(rng); n(s) = s*randn(rng)
function g(); while true; q = [rand(rng); n(2); n(.3); u(); u(); n(.3); u(); u(); n(.3); u(); u(); u()]; r = lm(q->genhalf(q).E, q; maxit=80); r[2]<1e-10 && return genhalf(r[1]).U; end; end
function g7(); while true; q = [rand(rng); n(1); n(.3); u(); u(); n(.3); u(); u(); u(); u(); u()]; r = try lm(q->t7half(q).E, q; maxit=80); catch; continue; end; H = t7half(r[1]); r[2]<1e-10 && minimum(abs(H.x[i]-H.x[j]) for i in 5:12 for j in [1;5:i-1])>1e-2 && return H.U; end; end
for k in 1:4
    L = k>9 ? g7() : g(); R = g(); rl = compl([JJ(L) TT(L) [L; zeros(1,3)]]'); A = [JJ(L) TT(L) [L;zeros(1,3)]]
    sA = svdvals(A); nl = nullspace(A; atol=1e-7*sA[1]); B = [JJ(R) -TT(R)+[R;zeros(1,3)] [R;zeros(1,3)]]; nr = nullspace(B; atol=1e-7)   # reflected: J, s=1-t, 1
    # x = (MJ, Mt, M), entries [v,u]; left relation: sum_u MJ[v,u]a_u + Mt[v,u]b_u + M[v,u]c_u = 0; right: on v
    rowsL = [vcat([kron(nl[3i+1:3i+3,c], I(3)[:,v]) for i in 0:2]...) for c in 1:size(nl,2) for v in 1:3]
    B2 = [JJ(R) TT(R) [R;zeros(1,3)]]; nr = nullspace(B2; atol=1e-7*svdvals(B2)[1])          # relation sum Jv a + s v b + v c = 0; B(sv,u) = B(v,u)-B(v,tu)
    rowsR = [(a=nr[1:3,c]; b=nr[4:6,c]; d=nr[7:9,c]; e=I(3)[:,u]; [kron(e,a); -kron(e,b); kron(e,d+b)]) for c in 1:size(nr,2) for u in 1:3]
    S = svdvals(Matrix(hcat(rowsL...,rowsR...)')); println(k>9 ? "t7 " : "gen", " relations ",size(nl,2)," ",size(nr,2),"  allowed dimension ",27-count(>(1e-6),S), "  ", S[max(end-3,1):end])
end
