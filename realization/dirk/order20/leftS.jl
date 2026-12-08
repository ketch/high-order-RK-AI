# Left end of type S, option I (a_12,12 = 0): sampler by root finding (NOTES.md, Section 5).
# An end: e (10) = xi,th,k6,x6,x7,k8,x8,x9,k10,x10 (k3, k4 given).  u in U(6) with H = Ju: H(x1) = H'(x1) = H(x2) = 0.
@isdefined(zdata) || include("zrecS.jl")
endU6(e::AbstractVector{S}) where S = begin; r = genE3(e); (r[1], ker(r[2][7:10],6), r[3]); end
ev(f, x) = dot(evp(x,length(f)),f)
"w = (e, x1, x2, al): u = cos al a + sin al b.  E6, E9, E10, u(x1), H(x1), H(x2), and (Ja*)(x2) = s2 (Ja*)(x1) on the rest of U(7) with f(x1) = 0"
function chain(w::AbstractVector{S}; full=false) where S
    E,U6,nd = endU6(w[1:10]); x1,x2,al = w[11:13]; l = sqrt(x1^2); u = U6*[cos(al),sin(al)]; H = Jv(u); n1 = norm(evp(x1,7)); n2 = norm(evp(x2,7)); U7 = span5(U6); r1 = U7'*evp(x1,7)
    V = U7*compl(reshape(r1,5,1)); JV = JJ(V); a = JV'*evp(x1,8); b = JV'*evp(x2,8); JH = Jv(H); s2 = ev(JH,x2)/ev(JH,x1); rs = b-s2*a; res = [E; ev(u,x1)/n1; ev(H,x1)/n1; ev(H,x2)/n2; rs/sqrt(sum(abs2,a)*s2^2+sum(abs2,b))]
    full ? (res=res, U6=U6, U7=U7, s2=s2, nd=nd) : res
end
"all starting triples (x1, x2, al) for an end"
function starts(e)
    _,U6,nd = endU6(e); a = U6[:,1]; b = U6[:,2]; Ja = Jv(a); Jb = Jv(b); g = collect(range(-2.,3.,length=1201)); out = Vector{Float64}[]
    for x1 in roots1(x->(ev(a,x)*ev(Jb,x)-ev(b,x)*ev(Ja,x))/(1e-12+x^4), g)
        abs(x1)<.02 && continue; al = atan(-ev(a,x1),ev(b,x1)); H = Jv(U6*[cos(al),sin(al)]); for x2 in roots1(x->ev(H,x)/(1e-12+x^2)/(x-x1)^2, g); (abs(x2)<.02 || abs(x2-x1)<.01) && continue; push!(out,[x1,x2,al]); end
    end
    out
end
"x3 candidates: det of the three conditions for s3, k13; then x4 free.  Returns (x3, s3, k13)"
function thirds(C, x1, x2)
    V = C.U7*compl([C.U7'*evp(x1,7) C.U7'*evp(x2,7)]); JV = JJ(V); a = JV'*evp(x1,8); g = collect(range(-2.,3.,length=1201)); M(x) = [a V'*evp(x,7) JV'*evp(x,8)]; out = Vector{Float64}[]
    for x in roots1(x->(m = M(x); det(m)/(norm(m[:,1])*norm(m[:,2])*norm(m[:,3])+1e-300)), g); (minimum(abs.(x.-[0,x1,x2]))<.01) && continue; m = M(x); c = m[:,1:2]\m[:,3]; norm(m[:,1:2]*c-m[:,3])<1e-6*norm(m[:,3]) && push!(out,[x,c[1],c[2]]); end
    out
end
"complete: x4 -> k14 and q (a, b), from p in U(7) with p(x_i) = 0"
function fourth(C, x1, x2, x3, x4)
    V = C.U7*compl([C.U7'*evp(x1,7) C.U7'*evp(x2,7) C.U7'*evp(x3,7)]); JV = JJ(V); c = [JV'*evp(x1,8) V'*evp(x4,7)]\(JV'*evp(x4,8)); p = V*compl(V'*reshape(evp(x4,7),7,1))[:,1]; co = Mo7*p; r = polydiv(co,[x1,x2,x3,x4]); c, r
end
const Mo7 = tab(Float64)[5][1:7,1:7]
"t p(t)/ (t prod (t-x_i)): quadratic, monic: (a,b)"
function polydiv(co, xs); q = copy(co); for x in xs; n = length(q); h = zeros(n-1); h[n-1] = q[n]; for i in n-2:-1:1; h[i] = q[i+1]+x*h[i+1]; end; q = h; end; [q[2]/q[3],q[1]/q[3]]; end
