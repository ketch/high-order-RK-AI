# walk in the 4-parameter family of general linear zeros, attempts to reach type t7.  walk.jl ZEROFILE SEED SECONDS OUTGEN OUTT7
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
function main()
    Z = [parse.(Float64,split(l)) for l in eachline(ARGS[1])]; t0 = time(); o1 = open(ARGS[4],"a"); o2 = open(ARGS[5],"a"); steps = 0; at = 0; ok = 0; bs = Inf; last7 = Float64[]
    q = rand(rng,Z); q,r = newton(q); @printf("start residual %.1e cost %.2f\n", r, cost(q)); cq = cost(q); h = .02
    while time()-t0<tmax
        F = svd(ForwardDiff.jacobian(fg,q);full=true); N = F.V[:,13:16]; d = N*randn(rng,4); y,r = newton(q+h*rand(rng)*d/norm(d)); steps += 1
        if r<1e-9 && norm(y-q)<3h && sep(ng(y))>2e-3; cy = cost(y); if cy<cq+.15*randexp(rng); q,cq = y,cy; end; h = min(1.15h,.3); else; h = max(.7h,2e-3); end
        if cq<bs-.05; bs = cq; @printf("step %d cost %.3f sep %.1e nodes %s\n",steps,cq,sep(ng(q)),string(round.(ng(q),digits=3))); flush(stdout); end
        if steps%25==0
            println(o1,join(q," ")); flush(o1); at += 1; s = try tot7(rand(rng)<.5 ? q : swap(q)); catch e; e isa InterruptException && rethrow(); println("error ",typeof(e)); nothing; end; s === nothing && continue; push!(last7,s[2])
            if s[2]<1e-9; n = n7(s[1]); sep(n)>1e-3 || continue; ok += 1; sv = svdvals(ForwardDiff.jacobian(f7,s[1])); @printf("T7 ZERO res %.0e sep %.1e nodes %s sv12 %.1e sv13 %.1e\n",s[2],sep(n),string(round.(n,digits=3)),sv[12],sv[13]); println(o2,join(s[1]," ")); flush(o2); flush(stdout); end
        end
    end
    println("steps ",steps," attempts ",at," t7 zeros ",ok," final residuals ",round.(sort(last7)[1:min(end,8)],sigdigits=2))
end
main()
