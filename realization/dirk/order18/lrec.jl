# Stages 2..8 of a left end of type t7 from its live data, and k3, k4 from h(m^2) = h(c m^2) = 0.
@isdefined(sample_gen) || include("halves.jl")
const ORD8 = [99,2,3,4,5,5,6,6]
"rows r_s and A for stages 1..n from functionals nu, orders ord, nodes x, diagonal k (../upper, Lemma 2')"
function tableau(nu, ord, x::Vector{S}, k, n) where S
    T, Jm = tab(basetype(S))[1:2]; r = zeros(S,n,n); A = zeros(S,n,n); r[1,1] = 1; t1 = evp(one(S),1)[1]; err = zero(S)
    for s in 2:n
        j = ord[s]; av = [i for i in 2:s-1 if ord[i] >= j-1]; v = nu[s]
        comb(c1, rhs) = (w = zeros(S,n); w[1] = c1; if !isempty(av); M = hc([nu[i][1:j-1] for i in av]); c = lsqv(M, rhs); err = max(err, norm(M*c-rhs)/norm(v)); for (a,i) in enumerate(av); w += c[a]*r[i,:]; end; end; w)
        mp = comb(-v[1]/t1, -(T[1:j,1:j-1]'*v[1:j]-x[s]*v[1:j-1])); g = comb(v[1]/t1, Jm[1:j,1:j-1]'*v[1:j]-k[s]*v[1:j-1])
        m = zeros(S,n); for l in 1:s-1; m[l] = mp[l]/(x[l]-x[s]); end
        z = sum(m); A[s,:] = (g+A'*m-k[s]*m)/z; A[s,s] = k[s]; r[s,:] = -m; r[s,s] = z
    end
    r, A, err
end
"residual: span(nu7,nu8) = span(al,al1), and E6"
function res8(p, al, al1)
    nu,x,k,E = first8([p[1:2]; zero(p[1])+.1; zero(p[1])+.15; p[3:7]]); Q = compl([al al1]); [Q'*nu[7]; Q'*nu[8]; E]
end
"equations for m^2; k3k4 = (k3,k4)"
function msq(p, k34::AbstractVector{S}, al) where S
    nu,x,k,E = first8([S.(p[1:2]); k34; S.(p[3:7])]); r,A,err = tableau(nu,ORD8,x,k,8); co = lsqv([nu[7] nu[8]], S.(al)); h = co[1]*r[7,:]+co[2]*r[8,:]
    c = A*ones(S,8); m = A*(c.^2)-c.^3/3; n = sqrt(sum(abs2,m)); s = sum(abs.(h).*m.^2); [dot(h,m.^2)/s, dot(h,c.*m.^2)/s], (r=r,A=A,h=h,c=c,m=m,err=err)
end
function recover(rng, q; tries=60)
    L = t7live(q); al, al1 = L.nu[1], L.nu[2]; out = []
    for _ in 1:tries
        l = q[1]; u() = l*(-.2+1.8rand(rng)); n(s) = s*randn(rng); p = [l*(.1+rand(rng)); n(1.5); l*n(.4); u(); u(); l*n(.4); u()]
        r = lm(p->res8(p,al,al1), p; maxit=80); r[2] < 1e-9 && maximum(abs,r[1]) < 20 && !any(norm(o[[1,3,4]]-r[1][[1,3,4]])<1e-4 for o in out) && push!(out, r[1])
    end
    out
end
