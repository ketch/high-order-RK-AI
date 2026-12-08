# walk in the 4-parameter family that makes two pairs of roots of F_left/t^2 coincide (type t7).  walk.jl ZEROFILE SEED SECONDS OUTGEN OUTT7
include("../halves.jl"); include("../poly16.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[2])); tmax = parse(Float64,ARGS[3])
U2(g,n) = U6of(g,n)
core(gl,nl,gr,nr,x) = (a = mid2(U2(gl,nl),x[1],x[2]); b = mid2(U2(gr,nr),x[3],x[4]); (a[1],b[1],joinres(a[2],b[2])))
fg(q) = (c = core(gg(q[1:5]),q[6],gg(q[7:11]),q[12],q[13:16]); [c[1];c[2];c[3][1]])
f7(q) = (c = core(tg(q[1],q[2],q[3]),q[4],gg(q[5:9]),q[10],q[11:14]); [c[1];c[2];c[3][1]])
nodes(x,c) = [0; x[1:2]; c[3][3]; 1 .- x[3:4]; 1]
ng(q) = nodes(q[13:16],core(gg(q[1:5]),q[6],gg(q[7:11]),q[12],q[13:16])); n7(q) = [q[1:2]; nodes(q[11:14],core(tg(q[1],q[2],q[3]),q[4],gg(q[5:9]),q[10],q[11:14]))]
swap(q) = [q[7:12];q[1:6];q[15:16];q[13:14]]
cost(q) = (n = ng(q); -log(min(sep(n),.08))+.5*max(0,maximum(abs.(n.-.5))-.6)*10+.3*max(0,maximum(abs,q)-3))
function newton(q; it=8); for _ in 1:it; r = fg(q); norm(r)<3e-11 && return q,norm(r); F = svd(ForwardDiff.jacobian(fg,q)); q -= F.V[:,1:12]*((F.U[:,1:12]'*r)./F.S[1:12]); all(isfinite,q) || return q,Inf; end; q,norm(fg(q)); end
"continuation to t7: g_left -> tg(x,y,e) with increasing weight, inside the family"
function tot7(q)
    r = filter(x->true, polyroots(gg(q[1:5]))); g = gg(q[1:5]); best = (Inf,zeros(3))
    for _ in 1:12; s = lm(z->(tg(z[1],z[2],z[3])-g), [1.2rand(rng),1.2rand(rng),2rand(rng)-.5]; maxit=60, tol=1e-9); s[2]<best[1] && (best = (s[2],s[1])); end
    z = [q; best[2]]
    for w in (.03,.1,.3,1.,3.); z,res,_ = lm(z->[fg(z[1:16]); w*(tg(z[17],z[18],z[19])-gg(z[1:5]))], z; maxit=40, stepmax=.1); sep(ng(z[1:16]))<2e-3 && return nothing; end
    y = [z[17:19]; z[6:16]]; lm(f7, y; maxit=80, stepmax=.1)
end
croots(c) = (n = length(c)-1; C = zeros(n,n); for i in 1:n-1; C[i+1,i] = 1; end; C[:,n] = -c[1:n]/c[n+1]; complex.(eigvals(C)))
const PR = [((a,b),(c,d)) for a in 1:5 for b in a+1:5 for c in a+1:5 for d in c+1:5 if length(Set((a,b,c,d)))==4]
function pairs_(g); z = croots(g); best = (Inf,0.,0.,0.); for (p,r) in PR; x = (z[p[1]]+z[p[2]])/2; y = (z[r[1]]+z[r[2]])/2; D = abs(z[p[1]]-z[p[2]])^2+abs(z[r[1]]-z[r[2]])^2+4*(abs(imag(x))^2+abs(imag(y))^2); e = real(sum(z))-2real(x)-2real(y); D<best[1] && (best = (D,real(x),real(y),e)); end; best; end
cst(q) = (n = ng(q); b = pairs_(gg(q[1:5])); sp = sep([n;b[2];b[3]]); log(b[1]+1e-7)+.6*max(0,log(.02/sp))+5*max(0,maximum(abs.(n.-.5))-.8)+3*max(0,abs(b[2]-.5)-.8)+3*max(0,abs(b[3]-.5)-.8))
function main()
    Z = [parse.(Float64,split(l)) for l in eachline(ARGS[1])]; t0 = time(); o2 = open(ARGS[5],"a"); ch = 0; ok = 0; fin = Float64[]; dm = Float64[]
    while time()-t0<tmax
        q = rand(rng,Z); rand(rng)<.5 && (q = swap(q)); q,r = newton(q); r<1e-9 || continue; cq = cst(q); h = .05; ch += 1; b = (cq,q); T = .5
        for k in 1:1500
            N = svd(ForwardDiff.jacobian(fg,q);full=true).V[:,13:16]; d = N*randn(rng,4); y,r = newton(q+h*rand(rng)*d/norm(d))
            if r<1e-9 && norm(y-q)<3h && sep(ng(y))>2e-3; cy = cst(y); if cy<cq+T*randexp(rng); q,cq = y,cy; h = min(1.3h,.3); else; h = max(.9h,1e-4); end; else; h = max(.8h,1e-4); end
            cq<b[1] && (b = (cq,q)); T = .5*(1-k/1500); time()-t0>tmax && break
        end
        q = b[2]; p = pairs_(gg(q[1:5])); push!(dm,p[1]); s = lm(f7,[p[2];p[3];p[4];q[6:16]];maxit=150,stepmax=.1); push!(fin,s[2])
        if s[2]<1e-9; n = n7(s[1]); sv = svdvals(ForwardDiff.jacobian(f7,s[1])); ok += 1; @printf("T7 ZERO res %.0e sep %.1e nodes %s e nu %.3f %.3f sv12 %.1e sv13 %.1e\n",s[2],sep(n),string(round.(n,digits=3)),s[1][3],s[1][4],sv[12],sv[13]); println(o2,join(s[1]," ")); flush(o2); flush(stdout); end
    end
    println("chains ",ch," t7 zeros ",ok," smallest pair distances^2 ",round.(sort(dm)[1:min(end,8)],sigdigits=2)," residuals ",round.(sort(fin)[1:min(end,8)],sigdigits=2))
end
main()
