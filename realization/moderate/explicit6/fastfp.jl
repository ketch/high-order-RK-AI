# Fast version of the equations of fp6.jl (with the profile values tau as unknowns): same unknowns, same equations up to rotations of blocks. Uses the primitives of fast.jl. PURE = 1, NX = 0 only.
include("prim.jl")
function eqfp(p::FP{T}, v::Vector{S}; quad=true) where {T,S}
    for y in nodesof(p, v); abs(val(y)-.5) > YMAX && throw(DomainError(val(y), "node")); end
    c = p.c; K = p.K; n = p.nT; N1 = c.N+1; TM, JM = c.TM, c.JM; m = length(p.ords); r = S[]; nst = m+n
    U = [Sub{S}(Matrix{S}(undef, j+1, length(p.U0[j+1])), length(p.U0[j+1]), j+1) for j in 0:K]; for j in 0:K, (k, u) in enumerate(p.U0[j+1]), a in 1:j+1; U[j+1].A[a, k] = u[a]; end
    h = Vector{S}(undef, 60); Hb = Vector{S}(undef, N1); C = Matrix{S}(undef, 60, 40); t1 = Vector{S}(undef, N1); t2 = Vector{S}(undef, N1); g = zeros(S, N1); co = Vector{S}(undef, 60); R = Matrix{S}(undef, 40, 40); co2 = Vector{S}(undef, 60)
    Hs = [p.ords; fill(K, n)]; ys = Vector{S}(undef, nst); nus = zeros(S, N1, nst); fs = fpar(p); i = 0; lastf = zeros(S, N1); jf = false
    for k in 1:m
        H = p.ords[k]; L = U[H]; B = U[H+1]; f = B.n-2L.n; xk = v[i+1]; for a in 1:H+1; s = S(T(c.G[k, 1, a])); for b in 1:f-1; s += v[i+1+b]*T(c.G[k, b+1, a]); end; g[a] = s; end; i += f
        for b in 1:B.n; co[b] = cdot(B, b, g); end; if k == m && H == K-1 && L.n == 1; jf = true; for a in 1:H; lastf[a] = L.A[a, 1]; end; end
        for l in 1:L.n; u = view(L.A, :, l); tri!(t1, JM, u, H+1, H); tri!(t2, TM, u, H+1, H); @inbounds for a in 1:H; t2[a] -= xk*u[a]; end; for b in 1:B.n; C[b, l] = cdot(B, b, t1); C[b, L.n+l] = cdot(B, b, t2); end; end
        gsproj!(co, C, B.n, 2L.n); s = zero(S); for b in 1:B.n; s += co[b]^2; end; s = 1/sqrt(s); @inbounds for a in 1:H+1; z = zero(S); for b in 1:B.n; z += B.A[a, b]*co[b]; end; g[a] = s*z; end
        ys[k] = xk; for a in 1:H+1; nus[a, k] = g[a]; end; for j in 0:H; U[j+1].n > 0 && fcut!(U[j+1], g, h, Hb); end
    end
    x = v[p.nf+1:p.nf+n]; L = U[K]; Le = U[K+1]; E = [(b = basis(z, c.N, T); for a in K+2:N1; b[a] = zero(S); end; b) for z in x]; In = [(b = zeros(S, N1); trit!(b, JM, basis(z, c.N, T), K+1, N1); b) for z in x]
    if jf; tri!(t1, JM, lastf, K, K-1); for a in K+1:N1; t1[a] = zero(S); end; z = 1/sqrt(dt(t1, t1, K)); Jf = z .* t1; end
    for q in 1:n
        k = n+1-q; mm = L.n; W = zeros(S, N1); yk = v[p.nf+n+k]
        if k == 1 && mm > 0
            yk = x[1]; s = S(T(1e-14)); for l in 1:mm; s += cdot(L, l, In[1])^2; end; s = 1/sqrt(s); for l in 1:mm; tri!(t1, JM, view(L.A, :, l), K+1, K); push!(r, dt(In[1], t1, K+1)*s); end; W .= In[1]
        elseif mm == 0; W .= In[k]
        else
            jk = jf && k == n; no = 2(k-1); if jk; for l in 1:mm; co2[l] = cdot(L, l, Jf); end; end                                             # jk: the conditions on Jf are g(JJf) = 0 and g(Jf) = 0
            # basis of L with Jf first (jk): Householder reflection that maps Jf to the first coordinate
            if jk; a1 = co2[1]; sg = val(a1) >= 0 ? 1 : -1; for l in 1:mm; h[l] = co2[l]; end; h[1] += sg; b = zero(S); for l in 1:mm; b += h[l]^2; end; b = 2/b; for a in 1:L.d; z = zero(S); for l in 1:mm; z += L.A[a, l]*h[l]; end; z *= b; for l in 1:mm; L.A[a, l] -= z*h[l]; end; end; end
            for l in 1:mm
                u = view(L.A, :, l); tri!(t1, JM, u, K+1, K); if jk && l == 1; for a in 1:K; t2[a] = u[a]; end; t2[K+1] = zero(S); else; tri!(t2, TM, u, K+1, K); for a in 1:K; t2[a] -= yk*u[a]; end; end
                co[l] = dt(In[k], t1, K+1); co[mm+l] = dt(In[k], t2, K+1); for b in 1:k-1; C[l, b] = dt(In[b], t1, K+1); C[mm+l, b] = dt(In[b], t2, K+1); C[l, k-1+b] = dt(E[b], t1, K+1); C[mm+l, k-1+b] = dt(E[b], t2, K+1); end
            end
            if no <= 2mm; no > 0 && lsq!(co2, C, co, 2mm, no, R); else                                                                            # more coefficients than conditions: least norm
                Ct = Matrix{S}(undef, no, 2mm); for a in 1:2mm, b in 1:no; Ct[b, a] = C[a, b]; end; minnorm!(co2, Ct, co, no, 2mm, R); end
            for a in 1:K+1; s = In[k][a]; for b in 1:k-1; s += co2[b]*In[b][a]+co2[k-1+b]*E[b][a]; end; W[a] = s; end; s = S(T(1e-14)); for l in 1:mm; s += cdot(L, l, W)^2; end; s = 1/sqrt(s); W .*= s; if no < 2mm; for l in 1:2mm; push!(r, co[l]*s); end; end
        end
        for a in 1:N1; g[a] = zero(S); end; for l in 1:Le.n; z = cdot(Le, l, W); for a in 1:K+1; g[a] += z*Le.A[a, l]; end; end; if mm == 0; z = 1/sqrt(dt(g, g, K+1)); g .*= z; end; ys[m+q] = yk; for a in 1:K+1; nus[a, m+q] = g[a]; end; fcut!(L, W, h, Hb); fcut!(Le, g, h, Hb)
    end
    quad && !isempty(p.pc) && quadrows!(r, p, v, Hs, ys, nus, fs, C, R, co, co2); r
end
"rows of the stages as vectors over the stages, and the quadratic conditions with the profile values as unknowns (rows of order >= 2v)"
function quadrows!(r, p::FP{T}, v::Vector{S}, Hs, ys, nus, fs, C, R, co, co2) where {T,S}
    c = p.c; n0 = length(p.pc); nst = length(Hs); ns = n0+1+nst; np = p.np; nt = length(p.pt); q = p.q; nr = 2+q+nst; N1 = c.N+1; nb = nun(p); e1 = sqrt(T(12//10))
    nd = Vector{S}(undef, ns); for j in 1:n0; nd[j] = p.pc[j]; end; nd[n0+1] = one(S); ts = zeros(S, ns, nt); for i in 1:nt, j in 1:n0; ts[j, i] = p.pt[i][j]; end; RW = zeros(S, ns, nr); FN = zeros(S, N1, nr); od = Vector{Int}(undef, nr)
    od[1] = 99; od[2] = q; b0 = basis(zero(T), c.N, T); b1 = basis(one(T), c.N, T); for a in 1:N1; FN[a, 1] = b0[a]; FN[a, 2] = b1[a]; end; RW[findfirst(iszero, p.pc), 1] = 1; RW[n0+1, 2] = 1; MO = moments(p)
    for i in 0:q-1; od[3+i] = q-1-i; for a in 1:N1; FN[a, 3+i] = MO[a, i+1]; end; for j in 1:n0; RW[j, 3+i] = p.pb[j]*p.pc[j]^i; end; end
    nq = 0; mp = Vector{S}(undef, ns); idx = Int[]; dtm = Matrix{S}(undef, ns, nt); ta = Vector{S}(undef, nt); on = one(S); pr1 = on
    for l in 1:nst
        H = Hs[l]; y = ys[l]; cnt = n0+l; empty!(idx); for a in 1:1+1+q+l-1; od[a] >= H-1 && push!(idx, a); end; na = length(idx)
        for a in 1:H; s = -y*nus[a, l]; for j in max(1, a-1):min(N1, a+1); s += c.TM[j, a]*nus[j, l]; end; co[a] = s; end                        # = -(g), g = -(t-y) nu on P_(H-1): M a + co = 0 gives M a = g
        if na <= H; for (j, a) in enumerate(idx), b in 1:H; C[b, j] = FN[b, a]; end; lsq!(co2, C, co, H, na, R); else; for (j, a) in enumerate(idx), b in 1:H; C[j, b] = FN[b, a]; end; minnorm!(co2, C, co, na, H, R); end
        for j in 1:cnt; mp[j] = zero(S); end; for (j, a) in enumerate(idx); z = co2[j]; @inbounds for k in 1:cnt; mp[k] += z*RW[k, a]; end; end
        for j in 1:cnt; mp[j] = val(nd[j]) == val(y) ? zero(S) : mp[j]/(nd[j]-y); end; n1 = nus[1, l]*e1; z = n1; for j in 1:cnt; z += mp[j]; end
        one1 = l <= length(fs) && fs[l] == 1; f0 = one1 ? pr1 : on; one1 && (pr1 *= 4y*(1-y)); f1 = one1 ? pr1 : on
        if H >= 2p.v
            nn = zero(S); for a in 1:N1; nn += nus[a, l]^2; end; nn = 1/sqrt(nn); for i in 1:nt; ta[i] = v[nb+nq*nt+i]; for j in 1:cnt; dtm[j, i] = ts[j, i]-ta[i]; end; end; nq += 1
            for i in 1:nt; s = -n1*ta[i]; for j in 1:cnt; s += mp[j]*dtm[j, i]; end; push!(r, s*nn/f0); end; quadp!(r, 1, np, 1, np, true, mp, dtm, ta, n1, nn/f1, cnt); H >= 2p.v+1 && quadp!(r, 1, np, np+1, nt, false, mp, dtm, ta, n1, nn/f1, cnt); for i in 1:nt; ts[cnt+1, i] = ta[i]; end
        else; for i in 1:nt; s = zero(S); for j in 1:cnt; s += mp[j]*ts[j, i]; end; ts[cnt+1, i] = s/z; end; end
        a = 2+q+l; od[a] = H; for b in 1:N1; FN[b, a] = nus[b, l]; end; for j in 1:cnt; RW[j, a] = -mp[j]; end; RW[cnt+1, a] = z; nd[cnt+1] = y
    end
end
function quadp!(r, i0, i1, j0, j1, sym, mp, dtm, ta, n1, fac, cnt)
    for i in i0:i1, j in (sym ? i : j0):j1; s = n1*ta[i]*ta[j]; @inbounds for k in 1:cnt; s += mp[k]*dtm[k, i]*dtm[k, j]; end; push!(r, s*fac); end
end
const MOM = Dict{Any,Any}()
moments(p::FP{T}) where T = get!(() -> reduce(hcat, [integral(p.c, one(T), z -> z^i) for i in 0:p.q-1]), MOM, (T, p.q, p.c.N))::Matrix{T}
