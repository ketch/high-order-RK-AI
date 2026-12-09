# Full linear system at (17,28) in the 16+16 numbers of the two real ends.
@isdefined(tableau) || include("lrec.jl"); @isdefined(half28) || include("lin28.jl")
"one end: q (16) = xi,th,k6,x6,x7,k8,x8,x9,k10,x10,x11,x12,k13,x13,k14,x14; 3+2+1 equations"
function fhalf(q::AbstractVector{S}) where S
    H = genhalf(q[1:12]); Rf = [H.nu[11] H.nu[12]]; n13,V2,e13 = addst(H.U,Rf,q[13],q[14]); n14,V1,_ = addst(V2,[Rf n13],q[15],q[16])
    (E=[H.E;e13], F=[Rf n13 n14], nu=[H.nu;[n13];[n14]], x=[H.x;q[14];q[16]], k=[H.k;q[13];q[15]])
end
full28(z) = (L = fhalf(z[1:16]); R = fhalf(z[17:32]); [L.E;R.E;joinM(L,R);z[15];z[31]])
allnodes28(z) = (L = fhalf(z[1:16]); R = fhalf(z[17:32]); [L.x;reverse(1 .- R.x)])
const RKF = 25         # 6+6 equations of the ends, 13 of the join (a_14,14 = a_15,15 = 0 follow); 32-25 = 7 = 5 visible and 2 hidden parameters, see NOTES.md
