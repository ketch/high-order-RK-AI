# build43b.jl IN LINE OUT BITS SEED [lin] : tableaux with 43 stages from a joint zero w (45 numbers, tmp/zl.jl or tmp/zq.jl).
# 1. Newton's method for FJ43 in high precision.  2. OUT.lin: tableau without the tree equation (order 21 for linear problems only).
# 3. Tree equation in one variable: k3', k4' enter only there; values at random points (k3',k4'), then bisection and the secant method on segments with a change of sign.  Every solution is stored as OUT.1, OUT.2, ... (tableaux) and a line in OUT.sol.
include("joint43.jl"); include("join43.jl"); using Random, Printf; const B = BigFloat
f6(x) = Float64.(x)
function newtonF(w)
    tol = B(2)^(-precision(B)*0.8); no = Inf; U = V = K = nothing
    for it in 1:80
        r = FJ43(w); n = Float64(norm(r)); n<tol && (println("linear part: ",it," steps, residual ",n); return w); (it>6 && n>.5no) && error("no convergence, residual $n"); no = n
        if it<9; J = ForwardDiff.jacobian(FJ43,w); F = svd(f6(J);full=true); it==1 && println("residual ",n," singular values ",round.(F.S[RJ43-2:RJ43+1],sigdigits=3)); U = B.(F.U[:,1:RJ43]); V = B.(F.V[:,1:RJ43]); K = U'*J*V; end
        d = V*lsqv(K,U'*r); @printf("  %d residual %.1e correction %.1e\n",it,n,Float64(norm(d))); flush(stdout); w -= d
    end
    error("no convergence")
end
function out(w, file, txt)
    L = leftpart43(hof43(dof(w[1:29]),w[30:45]);k3=B(1)/10,k4=B(3)/20); R = right43(w[1:29]); A,b,cc,info = join43(L,R,2:16); n = 43; println(info); isfile(file) && error("output file exists"); (maximum(abs,A)<1e40 && maximum(abs,sum(A,dims=2)-cc)<B(2)^(-precision(B)/2)) || (println("  degenerate point (entries of A without bound), not stored"); return nothing)
    d = sort([(Float64(abs(cc[i]-cc[j])),i,j) for i in 1:n for j in i+1:n]); println("closest nodes ",d[1:3]); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(file,"w") do io; println(io,"# DIRK, 43 stages, ",txt,"; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=16 ? "0" : fs(b[i])); end; end
    cc, b, A
end
function main()
    setprecision(B,parse(Int,ARGS[4])); rng = MersenneTwister(parse(Int,ARGS[5])); w = newtonF(parse.(B,split(readlines(ARGS[1])[parse(Int,ARGS[2])]))[1:45])
    Q = live43(w[1:29]); mo,bt = consist43(Q); println("moments ",Float64(maximum(abs,mo))," with t ",Float64(maximum(abs,bt))," tree ",Float64(tree43(Q))); o = out(w,ARGS[3]*".lin","order 21 for linear problems only"); o===nothing && return; cc = o[1]; println("nodes ",round.(f6(cc),digits=4)); flush(stdout); "lin" in ARGS && return
    S(k) = tree43(live43([w[1:27];k])); K = [B.(round.((.01 .+.8rand(rng,2)).*rand(rng,[-1,1],2),digits=6)) for _ in 1:40]; V = [S(k) for k in K]; println("tree sum between ",Float64(minimum(V))," and ",Float64(maximum(V)),", positive ",count(>(0),V)," of 40"); flush(stdout); p = findall(>(0),V); m = findall(<(0),V); (isempty(p) || isempty(m)) && (println("no change of sign"); return); ns = 0
    for _ in 1:24
        i = rand(rng,p); j = rand(rng,m); a = K[i]; b = K[j]; va = V[i]; vb = V[j]; ok = true
        for _ in 1:40; c = (a+b)/2; v = S(c); isfinite(v) || (ok = false; break); v>0 ? ((a,va) = (c,v)) : ((b,vb) = (c,v)); end
        e = b-a; t0 = B(0); v0 = va; t1 = B(1); v1 = vb; for _ in 1:30; v1==v0 && break; t2 = t1-v1*(t1-t0)/(v1-v0); t0 = t1; v0 = v1; t1 = t2; v1 = S(a+t1*e); abs(v1)<B(2)^(-precision(B)*.75) && break; end
        ok && abs(v1)<B(2)^(-precision(B)*.7) || (println("segment ",i," ",j,": a pole, not a zero, or no convergence ",Float64(v1)); continue); ns += 1; u = [w[1:27];a+t1*e;w[30:45]]; println("SOL ",ns," k3', k4' = ",f6(u[28:29])," tree ",Float64(v1)); out(u,ARGS[3]*".$ns","order 21")===nothing && (ns -= 1; continue); open(ARGS[3]*".sol","a") do io; println(io,join([string(round(x,sigdigits=110)) for x in u]," ")); end; flush(stdout); ns>=3 && return
    end
end
main()
