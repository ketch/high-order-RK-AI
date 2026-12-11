"""ustruct.py: structure of the spaces U_k(m) of DIRK ends modulo P (dumps of open_k).  Polynomials in T_k are vectors of the
coefficients of t^1..t^k.  Tests whether U_8(12) = Q_2(v0) = <v0, t v0, t^2 v0, J v0, t J v0, J^2 v0> for v0 spanning U_6(11)."""
import sys
import modtools as M
def J(v, P):   # coefficients t^1..t^k -> t^1..t^(k+1)
    return [0] + [x*M.inv(j+2, P) % P for j, x in enumerate(v)]
def tm(v, P): return [0] + list(v)
def pad(v, k): return list(v) + [0]*(k-len(v))
def span_dim(vs, P, k): return len(M.rref([pad(v, k) for v in vs], P, k)[0]) if vs else 0
def contained(vs, ws, P, k):   # span(vs) inside span(ws)?
    return span_dim(ws, P, k) == span_dim(ws + vs, P, k)
if __name__ == '__main__':
    for P, A, c in M.read_dumps(sys.argv[1])[:int(sys.argv[2]) if len(sys.argv) > 2 else 5]:
        T = M.Tab(P, A, c); Fs = T.F(9)
        dims = {(k, m): len(T.U(k, m, Fs)[0]) for k in (5, 6, 7, 8, 9) for m in range(8, T.n+1)}
        print('dim U_k(m), k = 5..9 (rows), m = 8..%d:' % T.n)
        for k in (5, 6, 7, 8, 9): print('   k=%d' % k, [dims[(k, m)] for m in range(8, T.n+1)])
        U6 = T.U(6, 11, Fs)[0]
        if len(U6) == 1:
            v0 = U6[0]; Q2 = [v0, tm(v0, P), tm(tm(v0, P), P), J(v0, P), tm(J(v0, P), P), J(J(v0, P), P)]
            U8 = T.U(8, 12, Fs)[0]
            print('  U_6(11) = <v0>; dim Q_2(v0) =', span_dim(Q2, P, 8), '; U_8(12) dim', len(U8), '; Q_2(v0) in U_8(12):', contained(Q2, U8, P, 8),
                  '; U_7(12) = Q_1(v0)?', contained([v0, tm(v0, P), J(v0, P)], T.U(7, 12, Fs)[0], P, 7), len(T.U(7, 12, Fs)[0]))
