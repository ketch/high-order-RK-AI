# x22.jl SEED SECONDS OUT LEFT (bw.jl, for the first ten stages) : left ends of type T'' (leftX.jl) live stage by live stage, branch a_1 = 0; Newton's method (natF) with all parameters free; output h (25)
include("../leftX.jl"); include("../op21.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); LE = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]
# variables v = h[1:15] | x_1 | x_2,a_2 | ... ; scale fixed by the minimum norm steps only
hv(v) = (S = eltype(v); o = zero(S); n = length(v); x = S[v[16]]; a = S[o]; for i in 17:2:n; push!(x,v[i]); push!(a,v[i+1]); end; while length(x)<5; push!(x,o); push!(a,o); end; [v[1:15];x;a])
"numbers for k live stages; trivial zeros x_j = 0 and x_j = x_i divided out"
function fv(v, k); h = hv(v); r = resX5(h;up=k); l = .04*h[1]^2; i = length(r)-sum(6-j for j in 1:k); o = r[1:i]; for j in 1:k; d = one(v[1]); for x in [zero(v[1]);h[16:14+j]]; a = (h[15+j]-x)^2+h[20+j]^2; d *= sqrt((a+l)/a); end; o = [o;d*r[i+1:i+6-j]]; i += 6-j; end; o; end
const RKX = [3+4,3+8,3+11,3+13,3+14]          # E has rank 3; the five numbers of the first live stage rank 4
nl(v, k) = (N = nodesX(hv(v)); (N[1], N[2][1:17+k]))
okl(v, k) = ((d,n) = nl(v,k); d>0 && sep(n[[1;5:end]])/maximum(abs,n)>1e-3 && maximum(abs,v)<20)
function det2x(J1, J2, x); p = J1'*evp(x,9); q = J2'*evp(x,10); (q[1]*p[2]-q[2]*p[1])/x^5; end
"level 1 by hand: stages up to 16 at random, functional of stage 17 = f -> (Jf)(x_1), so det(J^2 v_i, J v_i)(x_1) = 0 for V(8) = <v_1,v_2>, k17 = (J^2 v/J v)(x_1), x17 = x_1-k17"
function lev1()
    h = rand(rng,LE); h = h/maximum(abs,h[11:14]); c = h[1]; nd(a,b) = c*(a+(b-a)*rand(rng)); u = [h[1:8];nd(-.5,2.2);nd(-.5,2.2);.3c*randn(rng);nd(-.5,2.2)]; p = gp(u[1:6]); R = right17([p[1:2];p[5:12];u[7:12];0.;0.;0.];up=16); norm(R.E)<1e-8 || return nothing
    V = ker([R.R.P[:,1],R.R.P[:,2],R.n13,[v[1:8] for v in R.N9]...],8); J1 = JJ(V); J2 = JJ(J1); d(x) = det2x(J1,J2,x); xs = range(-c,2.5c,length=70).+rand(rng)*.05c; v = d.(xs); o = Float64[]
    for i in 1:69; (v[i]*v[i+1]<0 && xs[i]*xs[i+1]>0) || continue; a = xs[i]; b = xs[i+1]; fa = v[i]; for _ in 1:50; m = (a+b)/2; g = d(m); if g*fa>0; a = m; fa = g; else b = m; end; end; abs(d((a+b)/2))<1e-3*maximum(abs,v[max(1,i-1):min(end,i+2)]) && push!(o,(a+b)/2); end
    isempty(o) && return nothing; x1 = rand(rng,o); a = J1'*evp(x1,9); b = J2'*evp(x1,10); i = argmax(abs.(a)); k = b[i]/a[i]; e = compJ(evp(x1,10)); N = orth(hc(R.N9)); e = unit(e-N*(N'*e)); s = atan(-dot(e,FIX[1][1:9]),dot(e,FIX[2][1:9])); [u;k;x1-k;s;x1]
end
"level 2 by hand: V = V(8) after stage 15 (dimension 3), x_1 -> u in V with (Ju)(x_1) = (J^2u)(x_1) = 0, H = Ju, a_2 = JH/H(x_2), a_21 = a_2 H(x_2)/((x_2-x_1)u(x_1)).  Two equations for (x_1,x_2): (Ju)(x_2) = a_2u(x_2)+a_21u(x_1), and J, t on V/<u> (through eps_1 = (Jf)(x_1), eps_2 = (Jf)(x_2)-a_2f(x_2)-a_21f(x_1)) have a common eigenvector"
function eq2(q::AbstractVector{S}, V) where S
    x1,x2 = q; J1 = JJ(V); J2 = JJ(J1); T1 = TT(V); e(M,x) = M'*evp(x,size(M,1)); a1 = e(J1,x1); a2 = e(J2,x1); u = S[a1[2]*a2[3]-a1[3]*a2[2],a1[3]*a2[1]-a1[1]*a2[3],a1[1]*a2[2]-a1[2]*a2[1]]; u = unit(u); H = dot(e(J1,x2),u); JH = dot(e(J2,x2),u); u1 = dot(e(V,x1),u); u2 = dot(e(V,x2),u); a = JH/H; b = a*H/((x2-x1)*u1)
    E2(M) = (Jm = JJ(M); e(Jm,x2)-a*e(M,x2)-b*e(M,x1)); E1(M) = e(JJ(M),x1); f1 = (H-a*u2-b*u1)/sqrt(H^2+u2^2+1e-30); C = compl(reshape(u,3,1)); G = hcat(E1(V),E2(V))'*C; K = Matrix((lsq(Matrix(G'),Matrix((hcat(E1(J1),E2(J1))'*C)')))'); X = Matrix((lsq(Matrix(G'),Matrix((hcat(E1(T1),E2(T1))'*C)')))'); M = K*X-X*K
    (f=S[f1,(M[1,1]*M[2,2]-M[1,2]*M[2,1])/(sum(abs2,K)*sum(abs2,X))], K=K, X=X, a=a, b=b, M=M)
end
function lev2()
    h = rand(rng,LE); h = h/maximum(abs,h[11:14]); c = h[1]; nd(p,q) = c*(p+(q-p)*rand(rng)); u = [h[1:8];nd(-.5,2.2);nd(-.5,2.2)]; p = gp(u[1:6]); R = right17([p[1:2];p[5:12];u[7:10];zeros(5)];up=15); norm(R.E)<1e-8 || return nothing; V = ker([R.R.P[:,1],R.R.P[:,2],R.n13,[v[1:8] for v in R.N9]...],8)
    for _ in 1:25
        q = [nd(-.7,2.5),nd(-.7,2.5)]; q = new2(q->eq2(q,V).f,q); (q===nothing || minimum(abs,q)<.02c || abs(q[1]-q[2])<.02c || maximum(abs,q)>4c) && continue; D = eq2(q,V); (abs(D.a)>3 || abs(D.a)<1e-5 || abs(D.b)>50) && continue; F = svd(D.M'); w = F.U[:,1]; l = F.V[:,2]                # left eigenvector l of K and X: l'M = 0
        k16 = dot(l,D.K'*l); x16 = dot(l,D.X'*l); norm(D.K'*l-k16*l)+norm(D.X'*l-x16*l)<1e-6 || (l = [-F.V[2,1];F.V[1,1]]; k16 = dot(l,D.K'*l); x16 = dot(l,D.X'*l)); norm(D.K'*l-k16*l)+norm(D.X'*l-x16*l)<1e-6 || continue; k17 = D.K[1,1]+D.K[2,2]-k16; x17 = D.X[1,1]+D.X[2,2]-x16
        ev(x,n) = evp(x,n); e1 = compJ(ev(q[1],10)); e2 = compJ(ev(q[2],10))-D.a*ev(q[2],9)-D.b*ev(q[1],9); R2 = right17([p[1:2];p[5:12];u[7:10];k16;x16;zeros(3)];up=16); N = orth(hc(R2.N9)); P(e) = e-N*(N'*e); n = norm(P(e1))/norm(e1)>norm(P(e2))/norm(e2) ? P(e1) : P(e2); n = unit(n); s = atan(-dot(n,FIX[1][1:9]),dot(n,FIX[2][1:9])); return [u;k16;x16;k17;x17;s;q[1];q[2];D.a]
    end
    nothing
end
function new2(f, q); r = f(q); for it in 1:40; n = norm(r); n<1e-13 && return q; J = ForwardDiff.jacobian(f,q); all(isfinite,J) || return nothing; d = -J\r; all(isfinite,d) || return nothing; nd = norm(d); nd>.2 && (d *= .2/nd); la = 1.; while true; q2 = q+la*d; r2 = f(q2); if norm(r2)<n; q = q2; r = r2; break; end; la /= 2; la<1e-5 && return (n<1e-9 ? q : nothing); end; maximum(abs,q)>5 && return nothing; end; norm(r)<1e-9 ? q : nothing; end
function main()
    t0 = time(); io = open(ARGS[3],"a"); nt = zeros(Int,5); lv = zeros(Int,5); cb = [Float64[] for _ in 1:5]; Q = [Vector{Float64}[] for _ in 1:5]; tl = time(); TG = [2,60,60,60,10^6]
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," tries ",nt," reached ",lv," |c| of failures ",[round.(first(sort(a),3),sigdigits=2) for a in cb]); flush(stdout); end
        av = [k for k in 1:5 if k<=2 || !isempty(Q[k-1])]; lo = [k for k in av if length(Q[k])<TG[k]]; k = rand(rng)<.6 ? lo[1] : av[end]; rand(rng)<.1 && (k = 1); f(v) = fv(v,k); cand = Tuple{Float64,Vector{Float64}}[]
        if k==2; v = trycatch(lev2); nt[2] += 1; v===nothing && continue; r = norm(f(v)); lv[2]+length(cb[2])<5 && println("level 2 by hand: residual ",r," nodes ",round.(nl(v,2)[2],digits=3)); (r<1e-5 && trycatch(()->okl(v,2))===true) || (push!(cb[2],r); continue); r = trycatch(()->natF(f,v;rk=RKX[2])); (r!==nothing && r[2]<1e-9 && okl(r[1],2)) || continue; v = r[1]; lv[2] += 1; push!(Q[2],v); length(Q[2])>300 && popfirst!(Q[2]); lv[2]<3 && println("level 2 sv ",round.(svdvals(ForwardDiff.jacobian(f,v)),sigdigits=2)); continue; end
        if k==1; v = nt[1]<1 ? lev1() : trycatch(lev1); v===nothing && continue; nt[1] += 1; (norm(f(v))<1e-6 && trycatch(()->okl(v,1))===true) || (push!(cb[1],norm(f(v))); continue); lv[1] += 1; push!(Q[1],v); length(Q[1])>300 && popfirst!(Q[1]); lv[1]<3 && println("level 1 residual ",norm(f(v))," sv ",round.(svdvals(ForwardDiff.jacobian(f,v)),sigdigits=2)," nodes ",round.(nl(v,1)[2],digits=3)); continue; end
        for _ in 1:80
            if k==1; h = rand(rng,LE); h = h/maximum(abs,h[11:14]); c = h[1]; v = [h[1:8];c*(2rand(rng)-.2);c*(2rand(rng)-.2);.3c*randn(rng);c*(2rand(rng)-.2);.3c*randn(rng);c*(2rand(rng)-.2);pi*rand(rng);c*(3rand(rng)-.5)]; else v = [rand(rng,Q[k-1]);0.;0.]; c = v[1]; v[end-1] = c*(3rand(rng)-.7); v[end] = .3c*randn(rng); end
            r = trycatch(()->f(v)); (r===nothing || !all(isfinite,r) || trycatch(()->okl(v,k))!==true) && continue; push!(cand,(norm(r),v)); end
        isempty(cand) && continue; sort!(cand,by=first); b = nothing; for a in cand[1:min(end,10)]; J = trycatch(()->jac(f,a[2])); (J===nothing || !all(isfinite,J)) && continue; S = svd(J); n = norm((S.U[:,1:RKX[k]]'*f(a[2]))./S.S[1:RKX[k]]); (b===nothing || n<b[1]) && (b = (n,a[2])); end; b===nothing && continue; nt[k] += 1
        r = nt[k]==1 ? natF(f,b[2];rk=RKX[k]) : trycatch(()->natF(f,b[2];rk=RKX[k])); nt[k]==1 && println("level ",k," first |c| ",b[1]," numbers ",length(f(b[2]))," unknowns ",length(b[2])," |c| ",r===nothing ? 0 : r[2]); r===nothing && continue; v = r[1]; (r[2]<1e-9 && norm(f(v))<1e-8 && trycatch(()->okl(v,k))===true) || (push!(cb[k],r[2]); continue)
        lv[k] += 1; push!(Q[k],v); length(Q[k])>300 && popfirst!(Q[k]); k==5 && (println(io,join(hv(v)," ")); flush(io)); if lv[k]<=3; s = svdvals(ForwardDiff.jacobian(f,v)); @printf("level %d res %.0e sv %s\n  nodes %s k %s\n",k,norm(resX5(hv(v);up=k)),string(round.(s[max(1,RKX[k]-1):min(end,RKX[k]+2)],sigdigits=2)),string(round.(nl(v,k)[2],digits=3)),string(round.(hv(v)[21:20+k],digits=3))); flush(stdout); end
    end
    println("end ",nt," ",lv)
end
main()
