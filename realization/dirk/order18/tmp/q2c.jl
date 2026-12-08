# q2c.jl SEED SECONDS OUT LEFTPOOL.. : left ends with (M): Newton with projection in the 9-parameter family of left ends; denominators of (M) frozen in each step; output as q1.jl: v (6), p (16)
include("../leftS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
ins(y) = [y[1:13];zero(y[1]);y[14:15]]; del(p) = [p[1:13];p[15:16]]
F(w) = zres(ins(w[7:21]),zdata(w[1:6])); M(w) = msq(ins(w[7:21])); Mn(w) = msqnum(ins(w[7:21]))
"at equal nodes the relative sums of (M) tend to 0: false zeros"
sepL(w) = sep(first8(w[7:15])[2])/maximum(abs,w[1:4])
function newtM(w; rk=12, maxit=60)
    la = 1e-3; smax = .1; v = M(w)
    for it in 1:maxit
        de = Mn(w)[2]; v = M(w); norm(v)<1e-11 && return w,norm(v),it; T = tang(F,w,rk); G(x) = Mn(x)[1]./de; D = ForwardDiff.jacobian(G,w)*T; all(isfinite,D) || return w,norm(v),it; S = svd(D); st = false
        for tr in 1:10
            d = -T*(S.V*((S.S./(S.S.^2 .+(la*S.S[1])^2)).*(S.U'*v))); nd = norm(d); nd>smax && (d *= smax/nd); w2,ok = proj(F,w+d,rk); if ok && sepL(w2)>1.5e-3; v2 = G(w2); if all(isfinite,v2) && norm(v2)<norm(v)*(1-1e-3); w = w2; v = v2; la = max(la/6,1e-14); st = true; break; end; end; la *= 4; smax = max(smax/2,1e-6)
        end
        st || return w,norm(v),it; smax = min(4smax,.15)
    end
    w,norm(v),maxit
end
function main()
    L = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[4:end]]); t0 = time(); io = open(ARGS[3],"a"); n = 0; ns = 0; r = Float64[]; tl = time(); sv = svdvals(ForwardDiff.jacobian(F,[L[1][1:6];del(L[1][7:22])])); println("pool ",length(L)," sv ",round.(sv[11:14],sigdigits=2)); flush(stdout)
    while time()-t0<tmax
        q = rand(rng,L); w0 = [q[1:6];del(q[7:22])]; l = maximum(abs,q[1:4]); ks = [l*.5*randn(rng,2) for _ in 1:60]; s = [(w = copy(w0); w[9:10] = k; sepL(w)>5e-3 ? norm(M(w)) : Inf) for k in ks]; s[.!isfinite.(s)] .= Inf; w0[9:10] = ks[argmin(s)]; n += 1; a = trycatch(()->newtM(w0)); a===nothing && continue; push!(r,a[2])
        if a[2]<1e-10 && maximum(abs,a[1])<12; w = a[1]; nd = lefthalf(ins(w[7:21]),w[1:6]).x; s = sep(nd); if s>1e-3*maximum(abs,w[1:4]); ns += 1; println(io,join([w[1:6];ins(w[7:21])]," ")); flush(io); ns<=6 && (println("OK it ",a[3]," nodes ",round.(nd,digits=3)," th ",round(w[8],digits=3)); flush(stdout)); end; end
        if time()-tl>15; tl = time(); println("t ",round(time()-t0)," runs ",n," ok ",ns," median ",round(sort(r)[end÷2+1],sigdigits=2)); flush(stdout); end
    end
end
main()
