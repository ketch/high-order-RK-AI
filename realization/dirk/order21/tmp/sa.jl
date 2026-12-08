# sa.jl SEED SECONDS OUT LEFT.. (bw.jl or wb.jl: first eight numbers are used) : left ends of type S'' (left43.jl), branch k18 = 0, by steps (NOTES.md, Section 2).  Output h (26)
include("../left43.jl"); include("../op21.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); LE = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[4:end]])
evm(M, x) = M'*evp(x,size(M,1))
"stages 1..15 given by V = V(8) (8 x 3).  q = (x1,x2).  u in V with u(x1) = (Ju)(x1) = 0, H = Ju.  Equations: H(x2) = 0 and compatibility of (k16, beta).  Returns all data of stage 16 and live stages 1, 2"
function eqS(q::AbstractVector{S}, V) where S
    x1,x2 = q; J1 = JJ(V); J2 = JJ(J1); T1 = TT(V); a = evm(V,x1); b = evm(J1,x1); u = S[a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1]]; u = unit(u)
    H2 = dot(evm(J1,x2),u); s2 = dot(evm(J2,x2),u)/dot(evm(J2,x1),u); C = compl(reshape(u,3,1)); n0(M) = (JM = JJ(M); C'*(evm(JM,x2)-s2*evm(JM,x1))); A = n0(V); Bb = C'*a; Cc = n0(J1); D = C'*b; G = n0(T1)
    be = (G[1]*A[2]-G[2]*A[1])/(G[1]*Bb[2]+x1*Bb[1]*A[2]-G[2]*Bb[1]-x1*Bb[2]*A[1]); n = A-be*Bb; c = Cc-be*D; g = G-be*x1*Bb; m = n[1]^2+n[2]^2
    f2 = (c[1]*n[2]-c[2]*n[1])/(sqrt(sum(abs2,c)*m)+1e-300); (f=S[H2/(x2^2*(x2-x1)^2*sqrt(sum(abs2,evp(x2,4)))),f2], s2=s2, be=be, k16=dot(c,n)/m, x16=dot(g,n)/m, w=[-n[2],n[1]]/sqrt(m), C=C, V=V, b=b, a=a)
end
function new2(f, q; sm=.1); r = f(q); for it in 1:40; n = norm(r); n<1e-12 && return q; J = ForwardDiff.jacobian(f,q); all(isfinite,J) || return nothing; d = -J\r; all(isfinite,d) || return nothing; nd = norm(d); nd>sm && (d *= sm/nd); la = 1.; while true; q2 = q+la*d; r2 = f(q2); if norm(r2)<n; q = q2; r = r2; break; end; la /= 2; la<1e-4 && return (n<1e-10 ? q : nothing); end; maximum(abs,q)>5 && return nothing; end; norm(r)<1e-10 ? q : nothing; end
const cnt = zeros(Int,12)
"random stages 1..15, all (x1,x2) found -> list of h (first 17 numbers)"
function lev12()
    h = rand(rng,LE); h = h[1:8]/maximum(abs,h[1:4]); nd(a,b) = a+(b-a)*rand(rng); h0 = [h;nd(-.5,2.);nd(-.5,2.)]; Z = zero43([h0;zeros(16)];up=15); norm(Z.E)<1e-8 || return Vector{Float64}[]; V = ker([r8of(Z);Z.N9],8); out = Vector{Float64}[]; qs = Vector{Float64}[]; cnt[1] += 1
    for _ in 1:30
        q = [nd(-.7,2.5),nd(-.7,2.5)]; q = trycatch(()->new2(q->eqS(q,V).f,q)); (q===nothing || minimum(abs,q)<.02 || abs(q[1]-q[2])<.02 || any(norm(q-p)<1e-6 for p in qs)) && continue; push!(qs,q); cnt[2] += 1; D = eqS(q,V); f = D.C*D.w; k17 = dot(D.b,f)/dot(D.a,f); h = [h0;D.k16;D.x16;q[1];k17;q[2];D.s2;0.]; maximum(abs,h)<30 || continue; r = norm(res43([h;zeros(9)];up=2)); cnt[2]<=5 && println("level 2 residual ",r," h ",round.(h,digits=3)); r<1e-7 || continue; cnt[3] += 1; push!(out,h)
    end
    out
end
"V(8) after stage 15 and the rows 14, 15 for given x14, x15 (h0: first eight numbers)"
V15(h0, a) = (S = eltype(a); Z = zero43([S.(h0);a;zeros(S,16)];up=15); (ker([r8of(Z);Z.N9],8),Z.N9))
"live stage 3: v (5) = x1,x2,x3,x14,x15; four equations: eqS and rank 2 of [(Jf)(x1) f(x3) (Jf)(x3)], f in U(9) after stage 18, trivial zeros divided out"
function eq3(v::AbstractVector{S}, h0) where S
    V,N9 = V15(h0,v[4:5]); D = eqS(v[1:2],V); x1,x2,x3 = v; n2 = evp(x2,10)-D.s2*evp(x1,10); U = ker([N9;[unit(evp(x1,9)),unit(n2[1:9]),unit(compJ(n2))]],9); JU = JJ(U); P = compl(hcat(unit(evm(JU,x1)),unit(evm(U,x3)))); r = P'*evm(JU,x3); d = one(S); for y in (zero(S),x1,x2); d *= ((x3-y)^2+1e-12)/(1+(x3-y)^2); end; S[D.f;r/(d*sqrt(d))]
end
okn(h, m) = ((d,n) = nodes43(h;m=m); d>0 && sep(n[[1;5:end]])/maximum(abs,n)>1e-3 && maximum(abs,h)<40)
function next(h, m)           # candidates for live stage m (m = 3,4,5): matrix [(Jf)(x1) f(x) | (Jf)(x)], f in U(9)
    Z = zero43([h;zeros(26-length(h))]); U = ker([Z.N9;[unit(evp(x,9)) for x in h[IX[1:m-1]]]],9); JU = JJ(U); a = evm(JU,h[13]); x->(M = [a evm(U,x) evm(JU,x)])
end
function main()
    io = open(ARGS[3],"a"); t0 = time(); tl = time(); c3 = Float64[]; gr = collect(range(-.8,2.6,length=350)); nv = 0
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," ends, zeros 2, level 2, tries 3, level 3, level 4, level 5 ",cnt[1:7]," zeros 3, separated ",cnt[8:9]," residual 3 ",round.(first(sort(c3),4),sigdigits=2)); flush(stdout); end
        L = cnt[1]<2 ? lev12() : trycatch(lev12); L===nothing && continue
        for h in L
            trycatch(()->okn([h;zeros(9)],2))===true || continue; h0 = h[1:8]
            for x3 in (3.2rand(rng,10).-.7)
                cnt[4] += 1; v = [h[13],h[15],x3,h[9],h[10]]; f(v) = eq3(v,h0); r = cnt[4]==1 ? new2(f,v) : trycatch(()->new2(f,v)); r===nothing && continue; v = r; cnt[8] += 1; sep([0;v[1:3]])>.01 || continue; cnt[9] += 1; V,_ = V15(h0,v[4:5]); D = eqS(v[1:2],V); g = D.C*D.w; k17 = dot(D.b,g)/dot(D.a,g); h2 = [h0;v[4:5];D.k16;D.x16;v[1];k17;v[2];D.s2;0.]; maximum(abs,h2)<40 || continue; m = next(h2,3)(v[3]); c = m[:,1:2]\m[:,3]; h3 = [h2;v[3];c]; e = norm(res43([h3;zeros(6)];up=3)); push!(c3,e); (e<1e-7 && trycatch(()->okn([h3;zeros(6)],3))===true) || continue; cnt[5] += 1; l = maximum(abs,h3[1:4])
                cnt[5]<=3 && (println("level 3 res ",e," sv ",round.(svdvals(ForwardDiff.jacobian(f,v)),sigdigits=2)," nodes ",round.(nodes43([h3;zeros(6)];m=3)[2],digits=3)); flush(stdout)); M4 = next(h3,4)
                for x4 in roots1(x->(m = M4(x); det(m)/((1e-9+x^4)*prod((x-y)^2+1e-9 for y in h3[IX[1:3]]))),gr*l)
                    sep([0;h3[IX[1:3]];x4])>.005 || continue; m = M4(x4); s = m[:,1:2]\m[:,3]; h4 = [h3;x4;s]; cnt[6] += 1; M5 = next(h4,5)
                    for _ in 1:3
                        x5 = l*(2.2rand(rng)-.5); m = M5(x5); s = m[:,1:2]\m[:,3]; h5 = [h4;x5;s]; trycatch(()->okn(h5,5))===true || continue; e = norm(res43(h5)); e<1e-7 || continue; cnt[7] += 1; println(io,join(h5," ")); flush(io)
                        cnt[7]<=6 && (sv = svdvals(ForwardDiff.jacobian(v->res43(h26(v)),h25(h5))); @printf("LEFT er %.0e sv %s\n  nodes %s\n  q %s k %s s %s\n",e,string(round.(sv[16:20],sigdigits=2)),string(round.(nodes43(h5)[2],digits=3)),string(round.(q43(h5),digits=2)),string(round.(h5[[7,11,14,17,20,23,26]],digits=3)),string(round.(h5[[16,19,22,25]],digits=3))); flush(stdout))
                    end
                end
            end
        end
    end
    println("end ",cnt)
end
main()
