# fstep: residuals of step 1 (see step1.jl)
crossn(a, b) = (c = [a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1]]; c/(norm(a)*norm(b)))
function fstep(u::AbstractVector{S}, mode) where S
    if mode == "S"
        p = gp(u[1:6]; k3=zero(S)+K3, k4=zero(S)+K4); nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); B = ker(nu[7:10],6); x1 = u[7]
        ph = B'*evp(x1,6); ps = JJ(B)'*evp(x1,7); [E; (ph[1]*ps[2]-ph[2]*ps[1])/(norm(ph)*norm(ps))], [x; x1]
    else
        p = [t6p(u[1],u[2],u[3],zero(S)+K3,zero(S)+K4); u[4]]; nu,x,k,E = first8(p[1:9]); gen9!(nu,x,k,E,p[10]); B = ker(nu[7:9],6); x1 = u[5]
        ph = B'*evp(x1,6); ps = JJ(B)'*evp(x1,7); [E; crossn(ph, ps)], [x; x1]
    end
end
