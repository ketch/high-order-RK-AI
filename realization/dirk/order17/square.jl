# square.jl PARFILE : regular square subsystems at a solution (33 numbers z, p, k3, k4), in double precision
include("newtE.jl"); include("zrecE.jl")
w = parse.(Float64,split(readline(ARGS[1]))); z = w[1:22]; q = w[23:33]
"greedy choice of r independent rows (pivoted QR of the transpose)"
rows(J,r) = sort(qr(Matrix(J'),ColumnNorm()).p[1:r])
P = precond(live(z)); JL = ForwardDiff.jacobian(fl,z); r = rows(JL,16); println("fl: ",size(JL,1)," numbers (e | E6',E9',E10' | 12: functionals of 11', 12' in <G,JF> | G eigenvector | node of 12' = al | 2: p_8), residual ",norm(fl(z)),", singular values 16, 17: ",svdvals(JL)[16:17]); println("independent rows ",r," omitted ",setdiff(1:20,r))
println("smallest singular value of the 16 chosen rows ",svdvals(JL[r,:])[16])
JT = P*ForwardDiff.jacobian(raw7,z); println("tree sums (whitened) ",norm(P*raw7(z)))
raws = ForwardDiff.jacobian(raw7,z); s = 1 ./sums7(z)[2]; nm = ["t","ct","c^2t","y","cy","w"]; n = [1/sum(abs,v) for v in (b = vecs(live(z)); [b[1].*b[3].*x for x in (b[3],b[2].*b[3],b[2].^2 .*b[3],b[4],b[2].*b[4],b[5])])]
for om in 1:6; k = [setdiff(1:6,om);7]; M = [JL[r,:]; raws[k,:]./[norm(raws[i,:]) for i in k]]; println("omitted sum b t x, x = ",nm[om],": smallest singular value of the 22 x 22 matrix (tree rows normalized) ",svdvals(M)[22]); end
M = [JL[r,:];JT]; println("with all whitened sums: ",svdvals(M)[20:end])
D = zdata(z[1:5]); f(x) = [zres(x[1:9],D);msq2(x[1:9],x[10:11])[1]]; J = ForwardDiff.jacobian(f,q); c = sort(qr(J,ColumnNorm()).p[1:8]); println("left system: residual ",norm(f(q))," singular values ",svdvals(J)," fixed unknowns ",setdiff(1:11,c)," smallest singular value of the 8 x 8 matrix ",svdvals(J[:,c])[8])
println("z ",w[1:22]); println("q ",w[23:33]); F = leftF(z[1:5]).F; println("six functionals F,tF,JF,t^2F,tJF,J^2F on tP_6: singular values ",svdvals(sixF(F)))
