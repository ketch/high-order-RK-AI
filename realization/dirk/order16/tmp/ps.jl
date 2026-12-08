# ps.jl SEED SECONDS MODE(gen|t7) OUT NPOOL
include("../halves.jl"); include("../poly16.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); m7 = ARGS[3]=="t7"; np = parse(Int,ARGS[5]); nl = m7 ? 4 : 6
UL(q) = m7 ? U6of(tg(q[1],q[2],q[3]),q[4]) : U6of(gg(q[1:5]),q[6]); UR(q) = U6of(gg(q[1:5]),q[6])
# unknowns: left (nl), right (6), x11, x12, x11', x12'
function ft(q); a,U = mid2(UL(q[1:nl]),q[nl+7],q[nl+8]); b,V = mid2(UR(q[nl+1:nl+6]),q[nl+9],q[nl+10]); [a; b; joinres(U,V)[1]]; end
u() = -.1+1.2rand(rng)
function rf()                                                          # random monic quintic
    z = [1.0]; n = rand(rng,0:2); for _ in 1:n; a = u(); b = .4*rand(rng)^2; z = mulp(z,[a^2+b^2,-2a,1.]); end; for _ in 1:5-2n; z = mulp(z,[-u(),1.]); end
    if rand(rng)<.5; x = u(); y = u(); z = tg(x,y,-.5+2rand(rng)); z = z .+ 0; end; z[1:5]
end
function mk(left)
    q = (left && m7) ? [u(),u(),-.5+2rand(rng),u()] : [rf(); u()]; U6 = left ? UL(q) : UR(q); all(isfinite,U6) || return []; x = cub(U6); out = []
    for i in 1:length(x), j in 1:i-1; (max(abs(x[i]-.5),abs(x[j]-.5)) < .8 && abs(x[i]-x[j])>.01 && min(abs(x[i]),abs(x[j]))>.01) || continue
        e,U = mid2(U6,x[i],x[j]); norm(e)<1e-8 && push!(out,(q,x[i],x[j],U,[0;(left && m7) ? q[1:2] : Float64[];x[i];x[j]])); end
    out
end
function ndsep(q); a,U = mid2(UL(q[1:nl]),q[nl+7],q[nl+8]); b,V = mid2(UR(q[nl+1:nl+6]),q[nl+9],q[nl+10]); jr = joinres(U,V); sep([0;m7 ? q[1:2] : Float64[]; q[nl+7:nl+8]; jr[3]; 1 .- q[nl+9:nl+10]; 1]); end
const good = Tuple{Float64,Float64,Int}[]
function main()
    t0 = time(); io = open(ARGS[4],"a"); best = Float64[]; tr = 0; ok = 0; dg = 0; ro = 0; np0 = 0
    while time()-t0 < tmax
        A = []; while length(A)<np; append!(A,mk(true)); end; B = []; while length(B)<np; append!(B,mk(false)); end
        c = Tuple{Float64,Int,Int}[]
        for i in 1:length(A), j in 1:length(B); jr = joinres(A[i][4],B[j][4]); r = norm(jr[1]); x = jr[3]; (r > .15 || abs(x-.5)>.7) && continue; (minimum(abs.(A[i][5] .- x))<.02 || minimum(abs.(B[j][5] .- (1-x)))<.02) && continue; push!(c,(r,i,j)); end
        sort!(c); ro += 1; ro==1 && println("candidates ",length(c)," best ",c[1][1]," time ",time()-t0); flush(stdout)
        for (r0,i,j) in c[1:min(end,np÷4)]
            time()-t0>tmax && break; q = [A[i][1];B[j][1];A[i][2];A[i][3];B[j][2];B[j][3]]; tr += 1; res = 1.; it = 0
            for ch in 1:12; q,res,i1 = lm(ft,q;maxit=20,stepmax=.2); it += i1; (res<1e-9 || i1<20 || ndsep(q)<4e-3 || maximum(abs,q)>30 || (ch==3 && res>.02)) && break; end
            push!(best,res); sp = ndsep(q); sp<4e-3 && (dg += 1; continue); push!(good,(res,sp,it)); res<1e-9 || continue
            a,U = mid2(UL(q[1:nl]),q[nl+7],q[nl+8]); b,V = mid2(UR(q[nl+1:nl+6]),q[nl+9],q[nl+10]); jr = joinres(U,V); nd = [0;m7 ? q[1:2] : Float64[]; q[nl+7:nl+8]; jr[3]; 1 .- q[nl+9:nl+10]; 1]; s = sep(nd); ok += 1; sv = svdvals(ForwardDiff.jacobian(ft,q))
            @printf("ZERO res %.0e it %d sep %.1e k13 %.4f x13 %.4f maxq %.1f nodes %s sv ", res,it,s,jr[2],jr[3],maximum(abs,q),string(round.(nd,digits=3))); println(round.(sv[10:min(end,14)],sigdigits=2)); flush(stdout); println(io,join(q," ")); flush(io)
        end
    end
    println("not degenerate (res, sep, it) ",[round.(g,sigdigits=2) for g in sort(good)[1:min(end,8)]]," number ",length(good)); println("rounds ",ro," tries ",tr," zeros ",ok," degenerate ",dg," best nonzero ",round.(sort(filter(>(1e-9),best))[1:min(end,6)],sigdigits=2))
end
main()
