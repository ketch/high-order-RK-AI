# match22.jl : order 22 with 47 stages.  Node zeros u (nod22.jl) and real right ends v (right22.jl) joined by a continuation in V2 = V(9) after 20' (dimension 2 in tP_8; every V2 of the 14-dimensional Grassmannian belongs to finitely many right ends 1'..20', by count)
@isdefined(right20) || include("right22.jl"); @isdefined(rightg) || include("vis22.jl"); using Random
V2r(R) = ker([R.R.N9;R.N10],9)
"Q (35) = u (13) | v (22); N - (1-s) de lies in V2 of the right end.  Rank 5+7+14 = 26, 9 parameters (one of them hidden), without k3', k4'"
function H22(Q, C, de, s); N = sg(9).*res22(Q[1:13];full=true).n; N = N*inv22(C'*N)-(1-s)*de; R = right20(Q[14:35]); V = V2r(R); [res22(Q[1:13]);R.E;R.e;vec(N-V*(V'*N))]; end
"distance of the planes (sines of the angles)"
function dV(u, v); N = sg(9).*res22(u;full=true).n; V = V2r(right20(v)); norm(N-V*(V'*N)); end
start22(u, v) = (C = sg(9).*res22(u;full=true).n; V = V2r(right20(v)); (C, C-V*(V'*C)))
"the same with the visible right end (vis22.jl): y (31) = u (13) | gv (18).  Rank 5+4+14 = 23, 8 parameters"
function Hg(y, C, de, s); N = sg(9).*res22(y[1:13];full=true).n; N = N*inv22(C'*N)-(1-s)*de; R = rightg(y[14:31]); [res22(y[1:13]);R.e;vec(N-R.V2*(R.V2'*N))]; end
startg(u, a) = (C = sg(9).*res22(u;full=true).n; V = rightg(a).V2; (C, C-V*(V'*C)))
"eigenvalues of the pencil for 17', 18' (visible right end)"
function pencilg(a); R = rightg(a); V6 = ker(R.N9,9); n = compl(V6); r8 = [R.R.P[:,1],R.R.P[:,2],R.n13]; U2 = ker([r8;R.N9],8); K = compl(normcols(JJ(V6))); H = V6*compl(V6'*normcols(JJ(U2))); eigvals(K'*TT(H),K'*[H;zeros(1,4)]); end
"change of sign of f on [a,b] and bisection"
function root1(f, a, b, n, rng); X = range(a,b,length=n); y = f.(X); i = [i for i in 1:n-1 if y[i]*y[i+1]<0]; isempty(i) && return nothing; i = rand(rng,i); a = X[i]; b = X[i+1]; ya = y[i]; for _ in 1:52; c = (a+b)/2; yc = f(c); yc*ya>0 ? (a = c; ya = yc) : (b = c); end; c = (a+b)/2; abs(f(c))<1e-9 ? c : nothing; end
"random visible right end from a pool entry p: all four equations solved"
function randg(p, rng)
    a = [p[11:16];.3randn(rng);0.;rand(rng,2);.3randn(rng);rand(rng);.3;.4;.3randn(rng);0.;.3randn(rng);rand(rng)]; x = root1(x->rightg([a[1:7];x;a[9:18]]).e[1],-.3,1.3,33,rng); x===nothing && return nothing; a[8] = x; e = pencilg(a); r = [real(x) for x in e if abs(imag(x))<1e-12 && abs(real(x)-.5)<1.5 && abs(real(x))>1e-6]; length(r)<2 && return nothing; a[13:14] = shuffle(rng,r)[1:2]
    x = root1(x->rightg([a[1:15];x;a[17:18]]).e[4],-.3,1.3,33,rng); x===nothing && return nothing; a[16] = x; norm(rightg(a).e)<1e-8 ? a : nothing
end
