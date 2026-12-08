# l45.jl SEED SECONDS OUT LEFT POOL.. : 45 stages, middle block by levels for random real ends; output as o45.jl: h (18) | w (19) | y (5) | a (10) | o (5) | ex
include("../lev21.jl"); include("../joint45.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[5:end]]); LE = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]
ry() = -.1+1.2rand(rng)
function root1(f, a, b, n); xs = range(a,b,length=n).+rand(rng)*(b-a)/n; v = f.(xs); o = Float64[]; for i in 1:n-1; v[i]*v[i+1]<0 || continue; p = xs[i]; q = xs[i+1]; fp = v[i]; for _ in 1:50; m = (p+q)/2; g = f(m); if g*fp>0; p = m; fp = g; else q = m; end; end; m = (p+q)/2; abs(f(m))<1e-9 && push!(o,m); end; o; end
"Newton's method with two unknowns"
function new2(f, q); r = f(q); for it in 1:30; n = norm(r); n<1e-12 && return q; J = ForwardDiff.jacobian(f,q); d = -J\r; all(isfinite,d) || return nothing; nd = norm(d); nd>.3 && (d *= .3/nd); la = 1.; while true; q2 = q+la*d; r2 = f(q2); if norm(r2)<n; q = q2; r = r2; break; end; la /= 2; la<1e-4 && return nothing; end; maximum(abs,q)>4 && return nothing; end; norm(r)<1e-10 ? q : nothing; end
function main()
    t0 = time(); io = open(ARGS[3],"a"); lv = zeros(Int,6); nt = zeros(Int,6); ng = nb = 0; tl = time()
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," tries per level ",nt[1:5]," levels reached ",lv[1:5]," regular ",ng," bad check ",nb); flush(stdout); end
        w = start(P,rng); w===nothing && continue; R = right17(w); X = ker(R.N9,9); V8 = V8of(R); h = rand(rng,LE); h = h*((.6+.8rand(rng))/maximum(abs,h[11:14])); x = h[11:14]; used = [0;1;x;(1 .-w[[12,13,14,16,18]])]; N = Vector{Float64}[]; Lp = Vector{Float64}[]; M = Vector{Float64}[]; y = Float64[]; c = Vector{Float64}[]; ok = true
        for k in 1:5
            found = false
            for _ in 1:(k==1 ? 4 : 12)
                nt[k] += 1; yk = ry(); minimum(abs.(used.-yk))>.005 || continue; n = nlev(x,[y;yk],N,Lp); e(q) = ((m,r) = llev(X,V8,M,N,q); [r;dot(sg(10).*n,m)])
                if k==1; r = filter(z->minimum(abs.([used;yk].-(1-z)))>.004,root1(z->e([z])[2],-.4,1.4,50)); isempty(r) && continue; q = [rand(rng,r)]; else q = trycatch(()->new2(e,[ry(),.3randn(rng)])); (q===nothing || minimum(abs.([used;yk].-(1-q[1])))<.003 || abs(q[2])<1e-4 || abs(q[2])>3) && continue; end
                m = llev(X,V8,M,N,q)[1]; push!(y,yk); push!(N,n); push!(M,m); push!(Lp,sg(10).*m); push!(c,q); append!(used,[yk,1-q[1]]); found = true; break
            end
            found || (ok = false; break); lv[k] += 1
        end
        ok || continue; B = lowA(x,y,N); L = rowsA(x,y,B.a); p = pairR(L.N,dataX(X)); E = eigb(p.A,p.T); E===nothing && (nb += 1; continue); o = [argmin(abs.(E.l.-(1-q[1]))) for q in c]; (length(unique(o))==5 && norm(resO(E,o,1))<.05) || (nb += 1; nb<4 && println("bad: residual ",norm(resO(E,o,1))," sizes ",maximum(abs,B.A)," nodes ",E.l[o]," ",[1-q[1] for q in c]); continue)
        v = [h;w;y;B.a;o;1]; z,_,_ = from45(v); f(z) = F45(z,o,1); r = trycatch(()->proj(f,z,RK45;tol=1e-10)); (r!==nothing && r[2]) || (nb += 1; continue); z = r[1]; v = [z[1:14];0;z[15:51];o;1]; ng += 1; println(io,join(v," ")); flush(io); ng<=6 || continue; Q = live45(z,o); b = [Q.b1;Q.eta]; sv = svdvals(ForwardDiff.jacobian(f,z))
        @printf("ZERO %d F45 %.0e sv %s moments %.0e rows %.0e |b| %.0e..%.0e negative %d max left %.1e\n  y %s right %s k %s\n  G %s\n",ng,norm(f(z)),string(round.(sv[25:27],sigdigits=2)),maximum(abs,consist21(Q)),Q.err,minimum(abs,b),maximum(abs,b),sum(b.<0),maximum(abs,B.A),string(round.(y,digits=3)),string(round.([1-q[1] for q in c],digits=3)),string(round.(Q.Z.k[18:27],digits=3)),string(round.(raw10(Q),sigdigits=2))); flush(stdout)
    end
    println("end ",nt," ",lv," ",ng)
end
main()
