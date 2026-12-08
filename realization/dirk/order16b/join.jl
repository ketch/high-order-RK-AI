# Linear system at (16,26), type Q.  z (17): c9..c13 | xi,th,k6,x6,x7,k8,x8,x9,k10,x10,x11,x12 (right end, variable 1-t)
include("left.jl")
function linres(z); L = left5(z[1:5]); R = genhalf(z[6:17]); j = joinres(L.U,R.U); [L.e; R.E; j[1]]; end
function nodes(z); L = left5(z[1:5]); R = genhalf(z[6:17]); j = joinres(L.U,R.U); [0; z[1:5]; j[3]; 1 .- R.x[12:-1:5]; 1], j[2], R; end
