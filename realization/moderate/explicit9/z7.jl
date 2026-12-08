# julia z7.jl file.jsonl: nodes y_1 (of W_1), y_0 (of W_0, for x_1 = 0.37 and 0.9) for all zeros of rs7.jl
include("red7.jl"); include("dd.jl"); Q = Dict(o => R7(DD, o, 10, DD.(fill(.5, 4))) for o in 1:6)
for (i, l) in enumerate(readlines(ARGS[1]))
    arr(k) = parse.(Float64, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ",")); op = parse(Int, match(r"\"op\":(\d+)", l)[1]); q = withmk(Q[op], DD.(arr("mk"))); p = R7(Float64, op, 10, arr("mk")); v, r = lmd(z -> eqs(p, z), ddres(z -> eqs(q, z)), arr("v"); it=20, tol=1e-15); D = eqs(q, DD.(v); detail=true); c = q.p.c; i1 = 1:11; TM = c.TM[i1, i1]
    W1 = (c.JM'*D.raw[2])[i1]; k1 = D.S2'*W1; f2 = D.S2*k1; y1 = dot(W1, TM*f2)/dot(W1, f2); f1 = D.f1; function y0(x); W0 = (c.TM'*D.raw[2] .- x .* D.raw[2])[i1]; dot(W0, TM*f1)/dot(W0, f1); end
    @printf("%d op %d r %.0e y1 %.6f y0 %.6f %.6f y2 %.4f rho %.4f x %s d %.3f a %.3f\n", i, op, r, Float64(y1), Float64(y0(.37)), Float64(y0(.9)), Float64(D.y2), Float64(D.rho), round.(Float64.(D.x[2:end]), digits=3), Float64(D.d), Float64(D.m[1]))
end
