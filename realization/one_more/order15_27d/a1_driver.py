"""For the points of tmp/aafam1_c0.ms over F_p (msp_points.py output on stdin): v0, v0' and the middle-block test (pairmid)."""
import sys, subprocess
for line in sys.stdin:
    if not line.startswith('POINT'): print(line.rstrip()); continue
    f = line.split(); p = int(f[1]); val = dict(kv.split('=') for kv in f[2:]); val = {k: int(v) for k, v in val.items()}
    inv = lambda a: pow(a % p, p - 2, p)
    def v0(ta, sc):
        Cub = (1 + 35 * inv(36) * ta + 59 * inv(192) * ta**2 + inv(32) * ta**3) % p
        Qd = (11 * inv(36) + 5 * inv(24) * ta + inv(32) * ta**2) % p
        u = [-Cub, (3 * ta + 8) * Qd, (-3 * ta - 6) * Qd, ta * Qd, Qd]
        return [u[j] * pow(sc, 4 - j, p) % p for j in range(5)]
    a = v0(val['tau'], val['s']); b = v0(val['tau2'], val['s2'])
    out = subprocess.run(['./pairmid', str(p)] + list(map(str, a + b)), capture_output=True, text=True).stdout.strip()
    print(line.strip(), '| v0', a, "v0'", b, '|', out, flush=True)
