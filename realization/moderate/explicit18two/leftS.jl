# leftS.jl: left end of type S'' (explicit), 21 stages: Z = {2,..,16}, live stage 17 (order 8, value at x1), 18..21 (order 9, f(x_j)-s_j f(x1)).  Unit d = 1.  NOTES.md, Section 5.
# parameters k (curve II alpha F4), x3, x4, x5; x1, x2 = two zeros of G = J^2 om, om = J v0.  Everything else by linear equations.  Generic arithmetic.
tmk(f, n) = (for _ in 1:n; f = tm(f); end; f)
function v0k(k::T) where T
    p3 = pmul(T[0,1], pmul(T[-1,1], T[-one(T)/2,1])); u4 = sh(p3, k); h = Jp(u4); e = (72k^3-108k^2+12k+12)/(6k^4-10k^3+3k^2); T[0; 1; [e*h[j+1]/(j-1) for j in 2:5]], h, u4
end
"square linear system, partial pivoting"
function slv(A::Matrix{T}, b::Vector{T}) where T; A = hcat(A, b); n = length(b); for k in 1:n; p = k; for i in k+1:n; abs(val(A[i,k])) > abs(val(A[p,k])) && (p = i); end; p != k && (for j in 1:n+1; A[k,j], A[p,j] = A[p,j], A[k,j]; end); for i in 1:n; i == k && continue; f = A[i,k]/A[k,k]; for j in k:n+1; A[i,j] -= f*A[k,j]; end; end; end; T[A[i,n+1]/A[i,i] for i in 1:n]; end
Groots(v0) = rroots(Jp(Jp(Jp(v0)))[5:end])       # J^3 v0 = t^4*(quartic)
"s_j, the polynomials f3 (in E6), f4 of U_8, and e = (e1, e2) with f3 = (t^2+e1 t+e2) om + ..."
function leftS(k::T, i1, i2, x3::T, x4::T, x5::T) where T
    v0, h, u4 = v0k(k); om = Jp(v0); r = Groots(v0); (length(r) >= max(i1, i2)) || return nothing; x1, x2 = r[i1], r[i2]; G = Jp(Jp(om)); K = Jp(G); s2, s3 = ev(K,x2)/ev(K,x1), ev(K,x3)/ev(K,x1); Z(f) = pad(f, 10)
    L = [f->ev(f,x1), f->ev(f,x2), f->(F = Jp(f); ev(F,x2)-s2*ev(F,x1)), f->(F = Jp(f); ev(F,x3)-s3*ev(F,x1)), f->ev(f,x3)]; J1 = Jp(om); bs = [tm(om), om, J1, tm(J1), G]; cb(f0, c) = (f = Z(f0); for i in eachindex(c); f = f+c[i]*Z(bs[i]); end; f)
    sol(f0) = cb(f0, slv(T[l(g) for l in L, g in bs], T[-l(f0) for l in L])); g1 = sol(tmk(om, 2)); c1 = slv(T[l(g) for l in L, g in bs], T[-l(tmk(om, 2)) for l in L]); hA, hB = sol(v0), sol(tm(v0)); I(f, x) = ev(Jp(f), x)         # three elements that vanish at x1, x2, x3 and satisfy the conditions of 18, 19
    s4 = I(g1,x4)/I(g1,x1); w(f) = I(f,x4)-s4*I(f,x1); g2 = w(hB)*hA-w(hA)*hB; g2 = g2/sqrt(sum(abs2, g2)); fs = ev(g2,x4)*g1-ev(g1,x4)*g2; s5 = I(fs,x5)/I(fs,x1); rho = T[w(hB), -w(hA)]          # class of g2 = rho1 v0 + rho2 t v0 modulo E6
    (; k, v0, h, u4, om, x=T[x1,x2,x3,x4,x5], s=T[1,s2,s3,s4,s5], e1=c1[1], e2=c1[2], di=c1[1]^2-4c1[2], f3=g1, f4=g2, rho)
end
