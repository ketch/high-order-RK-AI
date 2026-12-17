# fchain: residuals of the left end up to live stage L (see chain.jl)
function fchain(u::AbstractVector{S}, mode, L, free, withF) where S
    n1 = mode == "S" ? 7 : 5; r1, nodes = fstep(u[1:n1], mode); x1 = u[n1]
    if mode == "S"
        p = gp(u[1:6]; k3=zero(S)+K3, k4=zero(S)+K4); nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); rows = [nu[9], nu[10]]
    else
        p = [t6p(u[1],u[2],u[3],zero(S)+K3,zero(S)+K4); u[4]]; nu,x,k,E = first8(p[1:9]); gen9!(nu,x,k,E,p[10]); rows = [nu[9]]
    end
    e1 = evp(x1,8); push!(rows, S.(unit(e1[1:7]))); out = copy(r1); pos = n1; xs = [x1]; ss = S[]
    for j in 2:L
        xj = u[pos+1]; kj = free[j-1] ? u[pos+2] : zero(S); sj = u[pos+2+free[j-1]]; pos += 2+free[j-1]
        ej = evp(xj,8); n = unit(ej - sj*e1); U7 = ker(rows,7); append!(out, shift(JJ(U7),U7,kj)'*n); push!(rows, S.(unit(ej[1:7]))); push!(xs, xj); push!(ss, sj)
    end
    if withF
        q = u[pos+1:pos+2]; W = words(xs, S[q[2],q[1],one(S)]); t = [dot(evp(xx,8), W.F) for xx in xs]; append!(out, [(ss[j-1]*t[1]-t[j])/sqrt(t[1]^2+t[j]^2) for j in 2:L])
    end
    out, [nodes; xs[2:end]]
end
