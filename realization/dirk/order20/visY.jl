# 39 stages, visible system: node system (patY.jl) and V3 = V(8) after 15' (chain 14', 15' explicit).
# Criterion: U2 = {f' : f in V3, f'(0) = 0} (dimension 2, = V(7) after 13') satisfies sU2 in U2+V3: 6 equations on Gr(3,8) (dimension 15), so 9 parameters, as counted for the stages 1'..15'.
@isdefined(stage16) || include("match39.jl")
function critV(V::AbstractMatrix{S}) where S
    e = tab(basetype(S))[5][1,1:8]; f = V*compl(V'*reshape(e,8,1)); U = orth(lsq(S.(Jmat(S)[1:8,1:7]),f)); U8 = [U;zeros(S,1,2)]; A = hcat(U8,V); C = compl(A); TU = TT(U); c = lsq(hcat(U8,V),TU); (res=vec(C'*TU), U=U, m=c[1:2,:])
end
"V(9) after 15' has dimension 7 (needed for 16'; without it critV has a second component with zeros that are not right ends): four numbers"
function e16(N, V::AbstractMatrix{S}) where S
    f = (V*compl(V'*N))[:,1]; C = compl(normcols(hcat([N;zeros(S,1,2)],TT(N),JJ(N)))); a = C'*[f;zero(S)]; u = compl(reshape(a,3,1)); [u'*(C'*Jv(f));u'*(C'*Tv(f))]
end
const S16 = Ref(true)
"y (18) = z (12) | c (6): V3 = V2 + <g>, g = compl(V2) c.  7+6+1+4 numbers, rank 14 expected: 4 parameters"
function visY(y::AbstractVector{S}; full=false) where S
    D = resY(y[1:12];full=true); N = sg(8).*D.n; c = y[13:18]; g = compl(N)*c; V = hcat(N,unit(g)); K = critV(V); r = S[D.res;K.res;sum(abs2,c)-1]; S16[] && (r = [r;e16(N,V)]); full ? (res=r, D=D, N=N, V=V, K=K) : r
end
"nodes (variable t) of 14', 15' (complex: NaN) and 16', k16"
function nodV(Y); m = Y.K.m; t = (m[1,1]+m[2,2])/2; d = t^2-(m[1,1]*m[2,2]-m[1,2]*m[2,1]); k,x,e,_ = stage16(Y.N,Y.V); (d>0 ? [1-t-sqrt(d),1-t+sqrt(d)] : [NaN,NaN], 1-x, k, e); end
