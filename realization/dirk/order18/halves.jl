# Halves with 12 stages for (16,25): general right half (12 numbers, 5 equations) and left half of type t7 from the live side (8 numbers, 4 equations); samplers by root finding.
include("lin16.jl"); include("t7left.jl")
"t7 left half, q = (x9, w0, w1, w2, s, x10, x11, x12); w, s in the variable t/x9"
function t7live(q::AbstractVector{S}) where S
    l = q[1]; o = one(S); u,v,b0,b1 = beline(q[2:4], o); sc = norm(b0)/norm(b1); be = b0+q[5]*sc*b1; e9, w6 = s9(u,v,be,o); y = q[6]/l
    d, A = det10(u,v,w6,be,o,y); k10, t10 = stage10(A); n = prod(norm(A[i,:]) for i in 1:3)
    Mo = tab(basetype(S))[5]; sca = [l^i for i in 1:7]; toph(f) = (j = length(f); Mo[1:j,1:j]'*(sca[1:j].*f))        # functional f(t/l ...) : value on t^i is l^i times value on (t/l)^i
    al = be[1:6]; al1 = be[2:7]; r9 = mev(o,7)-be; r10 = mev(y,7)-t10*be
    nu = [unit(toph(al)), unit(toph(al1)), unit(toph(r9)), unit(toph(r10))]
    n11,n12,E2,U,U7 = add1112(nu, q[7], q[8]); (E=[e9; d/n; E2], U=U, nu=[nu; [n11]; [n12]], k10=k10*l, t10=t10, be=be, u=u, x=S[q[1],q[6],q[7],q[8]])
end
cubroots(f, n) = (xs = [cos(pi*(2i-1)/(2n+2))*1.2+.5 for i in 1:n+1]; ys = f.(xs); V = [((x-.5)/1.2)^j for x in xs, j in 0:n]; c = V\ys; polyroots(c) .*1.2 .+.5)
function polyroots(c)
    n = length(c)-1; while n>0 && abs(c[n+1]) < 1e-12*maximum(abs,c); n -= 1; end; n==0 && return Float64[]
    C = zeros(n,n); for i in 1:n-1; C[i+1,i] = 1; end; C[:,n] = -c[1:n]/c[n+1]; e = eigvals(C); [real(z) for z in e if abs(imag(z)) < 1e-7*(1+abs(z))]
end
"all pairs (x11, x12) for given nu7..nu10"
function roots1112(nu)
    U6 = ker(nu,6); U7 = ker(nu[3:4],7); H = compl([nu[3] nu[4] unit(Jv(U6[:,1])) unit(Jv(U6[:,2]))]); JU = JJ(U7); TH = TT(H); out = Tuple{Float64,Float64}[]
    for x in cubroots(x->det([JU shift(TH,H,x)]), 3)
        abs(x-.5)<1.5 || continue; n11 = compl([JU shift(TH,H,x)[:,1:2]])[:,1]; Ub = ker([nu;[n11]],6); U7b = ker([nu[3],nu[4],n11],7); Hb = compl([nu[3] nu[4] n11[1:7] unit(Jv(Ub[:,1]))]); Jb = JJ(U7b); Tb = TT(Hb)
        for y in cubroots(y->det([n11 Jb shift(Tb,Hb,y)]), 3); abs(y-.5)<1.5 && push!(out,(x,y)); end
    end
    out
end
sep(x) = minimum(abs(x[i]-x[j]) for i in 1:length(x) for j in 1:i-1)
genE3(p) = (S = eltype(p); (nu,x,k,E) = first8([p[1:2]; zero(S)+.1; zero(S)+.15; p[3:7]]); gen910!(nu,x,k,E,p[8],p[9],p[10]); (E, nu, x))
function sample_gen(rng; G=nothing, ns=.1)
    u() = -.1+1.2rand(rng); n(s) = s*randn(rng)
    g = (G !== nothing && rand(rng)<.7) ? rand(rng,G)+ns*rand(rng)*randn(rng,10) : [rand(rng); n(2); n(.3); u(); u(); n(.3); u(); u(); n(.3); u()]
    r = lm(p->genE3(p)[1], g; maxit=40); r[2]<1e-9 || return []; g = r[1]; _,nu,x = genE3(g); (maximum(abs.(x[5:10].-.5))<1 && sep([0;x[5:10]])>3e-3) || return []
    [[g; a; b] for (a,b) in roots1112(nu[7:10]) if sep([0;x[5:10];a;b])>3e-3]
end
@isdefined(SGR) || const SGR = [tan(a) for a in range(-1.57,1.57,length=81)]; const YG = collect(range(-1.5,3.0,length=901))
function sample_t7(rng)
    r = [2*rand(rng)-.3 for _ in 1:3]; W = rand(rng)<.5 ? mulp([-r[1],1.],mulp([-r[2],1.],[-r[3],1.])) : mulp([-r[1],1.],[r[2]^2+r[3]^2,-2r[2],1.]); out = []
    u,v,b0,b1 = beline(W[1:3],1.); sc = norm(b0)/norm(b1)
    for s in roots1(s->s9(u,v,b0+s*sc*b1,1.)[1], SGR)
        be = b0+s*sc*b1; w6 = s9(u,v,be,1.)[2]
        for y in roots1(y->det10(u,v,w6,be,1.,y)[1]/(1e-9+abs(y)^3*abs(y-1)^2), YG)
            (abs(y)<.02 || abs(y-1)<.02) && continue
            for _ in 1:3
                l = .1+.95rand(rng); abs(l*y-.5)<.8 || continue; nu = t7live([l;W[1:3];s;l*y;.31;.72]).nu[1:4]
                for (a,b) in roots1112(nu); sep([0,l,l*y,a,b])>3e-3 && push!(out,[l;W[1:3];s;l*y;a;b]); end
            end
        end
    end
    out
end
