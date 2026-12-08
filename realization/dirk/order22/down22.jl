# down22.jl : from V(8) after 15' (peel22.jl) down to the six numbers g = (g',nu') of the ten stages 1'..10'
@isdefined(Fv) || include("vl22.jl"); @isdefined(gnu) || include("ends.jl")
"critV (visY.jl) for any size n: U = {f' : f in V, f'(0) = 0}, sU in U+V; m: s on U modulo V"
function critn(V::AbstractMatrix{S}) where S
    n = size(V,1); e = tab(basetype(S))[5][1,1:n]; f = V*compl(V'*reshape(S.(e),n,1)); U = orth(lsq(S.(Jmat(S)[1:n,1:n-1]),f)); A = hcat(up1(U),V); C = compl(A); TU = TT(U); c = lsq(A,TU); (res=norm(C'*TU), U=U, m=c[1:2,:])
end
disc2(m) = (m[1,1]-m[2,2])^2/4+m[1,2]*m[2,1]
eig2m(m) = (t = (m[1,1]+m[2,2])/2; d = sqrt(max(disc2(m),0)); [t-d,t+d])
"stage 13' (k,x real) for V(8) after 15': list of (k, x, f, disc for 11', 12', g)"
function ends13(V38)
    K = critV(V38); X = orth(hcat(up1(K.U),V38)); p = pencil2(K.U,X); out = []
    for (k,x,a) in solve2(p.M0,p.R1,p.R2); (isr(k) && isr(x)) || continue; f = unit(p.lift(real(a/a[argmax(abs.(a))]),real(k),real(x))); push!(out,fin13(K.U,f,real(k),real(x))); end
    out
end
fin13(U, f, k, x) = (c = critn(orth(hcat(U,f))); (k=k, x=x, f=f, disc=disc2(c.m), x11=eig2m(c.m), res=c.res, g=gnu(c.U)))
"the same stage after a small change of V(8): Newton's method from (k,x)"
function next13(V38, o)
    K = critV(V38); X = orth(hcat(up1(K.U),V38)); p = pencil2(K.U,X); C = compl(X); a = C'*up1(o.f-K.U*(K.U'*o.f)); c = a/dot(a,a); u = [a;o.k;o.x]
    for _ in 1:12; a = u[1:3]; G = p.M0-u[4]*p.R1-u[5]*p.R2; r = [G*a;dot(c,a)-1]; d = [G -p.R1*a -p.R2*a;c' 0 0]\r; (all(isfinite,d) && norm(d)<2) || return nothing; u -= d; norm(d)<1e-11 && return fin13(K.U,unit(p.lift(u[1:3],u[4],u[5])),u[4],u[5]); end
    nothing
end
