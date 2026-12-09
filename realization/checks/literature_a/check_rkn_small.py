"""Item 5, supplement: local-error check (mpmath, 50 digits) of two explicit RKN methods quoted in the
notes: Nystrom's order-4 method with 3 stages (N4; Sommeijer 1993, p. 230; HNW I Table 14.2) and
Nystrom's order-5 method with 4 stages (HNW I, Section II.14, Table 14.2). Problem: pendulum-type
system y1'' = -sin(y1) + y2^2/4, y2'' = -y1*y2 (nonlinear, coupled). The local errors in y and y'
should scale like h^(p+1); we print log2 of successive error ratios."""
import mpmath as mp

mp.mp.dps = 50
R = mp.mpf


def f(y):
    return [-mp.sin(y[0]) + y[1] ** 2 / 4, -y[0] * y[1]]


def rkn_step(A, b, d, c, y, v, h):
    s = len(b)
    F = []
    for i in range(s):
        Yi = [y[k] + c[i] * h * v[k] + h * h * sum(A[i][j] * F[j][k] for j in range(i)) for k in range(2)]
        F.append(f(Yi))
    y1 = [y[k] + h * v[k] + h * h * sum(b[i] * F[i][k] for i in range(s)) for k in range(2)]
    v1 = [v[k] + h * sum(d[i] * F[i][k] for i in range(s)) for k in range(2)]
    return y1, v1


y0 = [R("0.7"), R("0.3")]
v0 = [R("0.2"), R("-0.5")]
sol = mp.odefun(lambda t, u: [u[2], u[3]] + f(u[:2]), 0, y0 + v0, tol=mp.mpf(10) ** -45, degree=40)

Q = mp.mpf
methods = {
    "N4 (Nystrom 1925), 3 stages": (
        [[0, 0, 0], [Q(1) / 8, 0, 0], [0, Q(1) / 2, 0]],
        [Q(1) / 6, Q(1) / 3, 0], [Q(1) / 6, Q(4) / 6, Q(1) / 6], [0, Q(1) / 2, 1]),
    "Nystrom order 5, 4 stages (HNW I Table 14.2)": (
        [[0, 0, 0, 0], [Q(1) / 50, 0, 0, 0], [Q(-1) / 27, Q(7) / 27, 0, 0], [Q(3) / 10, Q(-2) / 35, Q(9) / 35, 0]],
        [Q(14) / 336, Q(100) / 336, Q(54) / 336, 0], [Q(14) / 336, Q(125) / 336, Q(162) / 336, Q(35) / 336],
        [0, Q(1) / 5, Q(2) / 3, 1]),
}
hs = [R("0.2") / 2 ** k for k in range(6)]
exact = {h: sol(h) for h in hs}
for name, (A, b, d, c) in methods.items():
    ey, ev = [], []
    for h in hs:
        y1, v1 = rkn_step(A, b, d, c, y0, v0, h)
        ex = exact[h]
        ey.append(max(abs(y1[k] - ex[k]) for k in range(2)))
        ev.append(max(abs(v1[k] - ex[2 + k]) for k in range(2)))
    sy = [mp.nstr(mp.log(ey[i] / ey[i + 1], 2), 4) for i in range(len(hs) - 1)]
    sv = [mp.nstr(mp.log(ev[i] / ev[i + 1], 2), 4) for i in range(len(hs) - 1)]
    print(name)
    print("   log2 ratios of local error in y :", sy)
    print("   log2 ratios of local error in y':", sv)
