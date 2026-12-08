# Pairs (node zero, real right end) with nearly the same V(8); solvers (used by tmp/hm.jl)
@isdefined(f20) || include("full20.jl")
"continuation in s from 0 to 1 for F(q,s) = 0 of rank rk"
function cont(F, q, rk; maxj=120, big=20., hmin=1e-4, h=.1)
    s = 0.; nj = 0; qo = q; so = 0.; first = true
    while s<1
        nj>maxj && return q,s,nj; s2 = min(1.,s+h); x = first ? q : q+(q-qo)*(s2-s)/(s-so); ok = false; f(x) = F(x,s2)
        for it in 1:6; r = f(x); n = norm(r); if n<1e-9; ok = true; break; end; (isfinite(n) && n<10) || break; nj += 1; J = ForwardDiff.jacobian(f,x); all(isfinite,J) || break; S = svd(J); d = S.V[:,1:rk]*((S.U[:,1:rk]'*r)./S.S[1:rk]); norm(d)>.3 && break; x -= d; end
        if ok && maximum(abs,x)<big; qo = q; so = s; q = x; s = s2; h *= 1.7; first = false; else h /= 3; h<hmin && return q,s,nj; end
    end
    q,1.,nj
end
"random right end from a pool entry; x13 from E13 = 0 by the secant method"
function start(P, rng)
    b = rand(rng,P)[1:10]; a() = -.1+1.2rand(rng); kk() = .3randn(rng); w = [b;kk();a();a();a();kk();a();kk();a();pi*rand(rng)]; e(x) = right17([b;w[11];x;w[13:19]];up=13).E[4]; x0 = w[12]; x1 = x0+.01; f0 = e(x0); f1 = e(x1)
    for _ in 1:12; abs(f1)<1e-13 && break; x2 = x1-f1*(x1-x0)/(f1-f0); (isfinite(x2) && abs(x2-.5)<1) || return nothing; x0 = x1; f0 = f1; x1 = x2; f1 = e(x1); end
    abs(f1)<1e-10 || return nothing; w[12] = x1; w
end
"q (26) = u (7) | w (19): fh (5), E (4), V(8) = <v> (8, rank 7)"
G20(q) = (u = q[1:7]; R = right17(q[8:end]); [fh(u);R.E;join20(dath(u),u,.3,R).res[1:8]])
const RG20 = 16
# Two steps (NOTES.md, Section 6b): v lies in V(8) after 15' (dimension 3): five equations for u and the stages 1'..15'; then 16', 17' and y2 (six numbers) from four equations.
"V(8) after 15'"
V815(w) = (R = right17([w[1:14];zeros(eltype(w),5)];up=15); (R.E, ker([R.R.P[:,1],R.R.P[:,2],R.n13,R.N9...],8)))
"q (21) = u (7) | w (14): fh (5), E (4), v in V(8) (8 numbers, rank 5)"
G15(q) = H15(q,zeros(8),0.)
"homotopy: v - (1-s) de lies in V(8); c: vector that fixes the sign of v"
function H15(q, de, s; c=nothing); u = q[1:7]; E,V = V815(q[8:21]); a = sg(8).*dath(u).n; c!==nothing && dot(a,c)<0 && (a = -a); a = a-(1-s)*de; [fh(u);E;a-V*(V'*a)]; end
function cont15(q; kw...); a = sg(8).*dath(q[1:7]).n; V = V815(q[8:21])[2]; de = a-V*(V'*a); cont((x,s)->H15(x,de,s;c=a),q,RG15;kw...); end
const RG15 = 14
"b (6) = y2 | k16,x16,k17,x17,s17: V(8) after 17' = <v> (rank 2) and the two equations for p_1"
B2(b, D, u, w) = join20(D,u,b[1],right17([w;b[2:6]])).res
