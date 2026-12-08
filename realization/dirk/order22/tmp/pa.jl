# pa.jl POOL.. : planted test of peel22.jl: right ends 1'..20' computed forwards (right22.jl) must be found again backwards from V_2
include("../peel22.jl"); include("../right22.jl"); include("../op21.jl"); using Random, Printf
rng = MersenneTwister(5); BLAS.set_num_threads(1); P = [parse.(Float64,split(l)) for f in ARGS for l in eachline(f)]
function planted()
    w = start(P,rng); w===nothing && return false; e = pencil(w); r = [real(x) for x in e if abs(imag(x))<1e-12 && abs(real(x))>1e-6]; length(r)<2 && return false
    v = Float64[w[1:16];r[1:2];.2;.4;.3;.6]; f(x) = right20([v[1:18];x[1];x[2];v[21:22]]).e[3]; x0 = .4; g(x) = f([v[19],x]); x1 = .41; for _ in 1:30; a = g(x0); b = g(x1); abs(b)<1e-13 && break; x0,x1 = x1,x1-b*(x1-x0)/(b-a); end; v[20] = x1; R = right20(v); norm([R.E;R.e])<1e-8 || return false
    V2 = ker([R.R.N9;R.N10],9); println("\nforward: e ",norm([R.E;R.e])," 17' ",v[17]," 18' ",v[18]," 19' ",v[19:20]," 20' ",v[21:22]," 16' ",v[15:16]); t = @elapsed (s,n) = reals2(V2); println("20': ",n," solutions, real ",[round.((k,x),digits=4) for (k,x,_) in s]," time ",t)
    i = findfirst(q->abs(q[1]-.3)+abs(q[2]-.6)<1e-4,s); i===nothing && (println("NOT FOUND"); return true); V3 = hcat(V2,s[i][3]); V3t = ker([R.R.N9;R.N10[1:3]],9); println("V3 distance ",norm(V3-V3t*(V3t'*V3))); V3 = orth(V3)
    c = curvek(V3,orth(hcat(XV3(V2),up1(s[i][3]))),v[20]); println("19': k ",[q[1] for q in c]); j = argmin([abs(q[1]-v[19]) for q in c]); V4 = orth(hcat(V3,c[j][2])); al,be,r = alpha(V4); println("relations for V4: ",norm(r)," eigenvalues ",eigvals(al)," expected 0 and ",e)
    E = eigen(al); o = [argmin(abs.(E.values.-v[17])),argmin(abs.(E.values.-v[18]))]; U = orth(U2of(V4,real(E.vectors[:,o[1]]),real(E.vectors[:,o[2]]))); r8 = [R.R.R.P[:,1],R.R.R.P[:,2],R.R.n13]; Ut = ker([r8;R.R.N9],8); println("U2 distance ",norm(U-Ut*(Ut'*U)))
    c = curvek(U,XV3(U),v[16]); println("16': k ",[q[1] for q in c]," expected ",v[15]); j = argmin([abs(q[1]-v[15]) for q in c]); println("criteria ",[crit16(U,q[2],q[1],v[16]) for q in c])
    y = [zeros(13);v[21];v[22];v[19];v[20];v[17];v[18];v[15];v[16]]; true
end
function main(); n = 0; for _ in 1:200; planted() && (n += 1); n>=5 && break; end; end
main()
