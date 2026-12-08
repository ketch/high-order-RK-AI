# Left part of type T' (18 stages) as input of joinparts
@isdefined(resV) || include("leftV.jl")
const ORDLV = [99,2,3,4,5,5,6,6,7,7,8,8,8,8,9,9,9,9]
function leftpart(h::AbstractVector{S}; k3=S(.1), k4=S(.15)) where S
    Z = zeroV(h;k3=k3,k4=k4); o = zero(S); e1,q1 = eig2(Z.R.M2,1); e2,q2 = eig2(Z.R.M2,-1); (nu=[Z.nu;[Z.R.P*q1];[Z.R.P*q2];[Z.n13];[Z.n14];[unit(evp(x,9)) for x in h[11:14]]], x=S[Z.x;e1;e2;h[8];h[10];h[11:14]], k=S[Z.k;o;o;h[7];h[9];h[15:18]], ord=ORDLV)
end
