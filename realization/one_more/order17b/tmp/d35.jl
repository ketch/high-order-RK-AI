include("../z35.jl"); BLAS.set_num_threads(1); g = MersenneTwister(5)
for de in 2:4; N = 400; ok = 0; fs = Float64[]; sh = 0; ff = Float64[]
  for _ in 1:N; v = start35(g); v, f = lm(v->left35(v, de)[4]*10, v, it=150); push!(fs, f); f < 1e-10 || continue; w = left35(v, de); gp = minimum(abs(w[1][i]-w[1][k]) for i in 2:8 for k in 1:i-1); gp > 1e-4 || continue; ok += 1
     sh < 6 && (sh += 1; println("dead ", de, " v ", round.(v[1:10], digits=4), " nodes ", round.(w[1], digits=4), " t ", round.(w[3], sigdigits=3), " P ", round.(w[2][:,5:8], sigdigits=3), " gap ", gp))
     y, f = lm(v->eq35(v, de), v, it=200); push!(ff, f); end
  println("dead ", de, " left part alone: solved ", ok, " of ", N, " median f ", sort(fs)[N÷2], "; then full: ", round.(sort(ff)[1:min(15,end)], sigdigits=2), " n ", length(ff)); flush(stdout); end
