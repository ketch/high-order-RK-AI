import sys, time, random
from sharp import *
K = Field(); Q = Field(True); mode = sys.argv[1]
if mode == 'blocks':
    for F, name, cases in ((Q, 'Q', [(3, 1, 1), (3, 2, 2), (4, 2, 1), (4, 3, 2)]), (K, 'mod P', [(N, w, a) for N in (1, 2, 5, 8, 12) for w in range(1, 6) for a in (1, 2, 3)]+[(20, 6, 4), (20, 4, 3)])):
        n = 0
        for N, w, a in cases:
            C = block(F, N, w, a, site_source(F)(2*a+w+2)); L = word_length(F, C, N, w); n += 1
            assert len(C[0]) == c_count(N, w, a) and L >= w-1
            if N >= w+1: assert L == w-1, (N, w, a, L)
        print(f"local blocks over {name}: {n} blocks have c(N,w,a) probes and realize words through length w-1; not w if N > w")
if mode == 'join':
    for F, name, cases in ((Q, 'Q', [(4, (1, 1), 1), (4, (2, 1), 2)]), (K, 'mod P', [(8, (1, 1), 2), (8, (2, 3), 2), (8, (3, 1), 1), (9, (1, 2, 1), 2), (10, (2, 2, 2), 2), (11, (3, 2, 2), 2), (12, (1,)*7, 2)])):
        for N, ws, a in cases:
            src = site_source(F); C = D = None
            for w in ws:
                Cn = block(F, N, w, a, src(2*a+w+2))
                C, D = (Cn, Cn) if C is None else (join(F, C, Cn, N), join(F, D, Cn, N, 'noKB1'))
            L = word_length(F, C, N, sum(ws)); Lw = word_length(F, D, N, sum(ws))
            print(f"over {name}, N={N}, widths {ws}: {len(C[0])} probes, words through length {L} (predicted {sum(ws)-1}); without K B_1: {Lw}", flush=True)
            assert L == sum(ws)-1
if mode == 'tableaux':
    exact = sys.argv[2] == 'Q'; F = Q if exact else K
    for p in range(2, int(sys.argv[3])+1):
        for label, power, wmax in (('R = k^(3/4)', None, None), ('R = k+1, blocks of width 1', lambda k: k+1, 1), ('R = k+2, blocks of width <= 2', lambda k: k+2, 2)):
            t = time.time()
            A, b, (s1, s, s2) = endpoint_method(F, p, 1200, power, wmax)
            bad = tree_residuals(F, A, b, p+1); ok = all(bad[n] == 0 for n in range(1, p+1))
            rec = Recorder(F, 1200); Y = dense_stages(F, rec, min(p, 9), power, wmax); Ad, Bd = rec.tableau(Y)
            bd = tree_residuals(F, Ad, Bd, min(p, 9), dense=True)
            if power is None: assert s1+s+s2 == count_endpoint(p), (s1+s+s2, count_endpoint(p))
            print(f"{'Q' if exact else 'mod P'} p={p}, {label}: endpoint method {s1}+{s}+{s2} calls, {len(A)} distinct stages, all trees through order p: {ok}, "
                  f"failing at p+1: {bad[p+1]}/{A81[p+1]}; continuous method of order {min(p, 9)}, {len(Ad)} stages: {not any(bd.values())}; {time.time()-t:.1f}s", flush=True)
            assert ok and not any(bd.values())
if mode == 'noreflect':
    for p in range(2, 9):
        A, b, _ = endpoint_method(K, p, 800, reflect=False); bad = tree_residuals(K, A, b, p)
        print(f"V(s) paired with F(s), p={p}: failing conditions by order {bad}")
if mode == 'series':
    for p in map(int, sys.argv[2:]):
        for label, power, wmax in (('R = k^(3/4)', None, None), ('R = k+1, blocks of width <= 2', lambda k: k+1, 2)):
            t = time.time(); A, b, (s1, s, s2) = endpoint_method(K, p, 3000, power, wmax)
            w = first_wrong_power(A, np.array([b*0, b]), [1], p+2)
            print(f"p={p}, {label}: {s1}+{s}+{s2} calls, {len(A)} distinct stages, first wrong power of h: {w[0]}; {time.time()-t:.1f}s", flush=True); assert w == [p+1]
if mode == 'counts':
    pub = {48: 600, 64: 948, 96: 1783, 128: 2758, 256: 7922}
    print({p: (count_endpoint(p), pub[p]) for p in pub}); g = lambda p: ((p+1)//2)**2+1
    cnt = {p: count_endpoint(p) for p in range(2, 3001)}
    print('p with count >= ceil(p/2)^2+1:', [p for p in cnt if cnt[p] >= g(p)][-8:], '(largest ones, p <= 3000); smallest p with count below:', min(p for p in cnt if cnt[p] < g(p)))
    hh = lambda p: (p*p-2*p+8)/4
    print('largest p <= 3000 with count >= min of both published bounds:', max(p for p in cnt if cnt[p] >= (min(g(p), hh(p)) if p % 2 == 0 else g(p))))
    for p in (160, 256, 1000, 10**4, 10**5, 10**6): print(p, count_endpoint(p), round(count_endpoint(p)/p**1.5, 3), ' (c-4/3) p^(1/4) =', round((count_endpoint(p)/p**1.5-4/3)*p**.25, 3))
