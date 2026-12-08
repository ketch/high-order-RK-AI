"""Replace the prescribed stage orders of numerical solutions by the orders that the stages actually have (tolerance 1e-9), so that the
reduced system has full rank at the solution. usage: python3 setorders.py in.jsonl out.jsonl [s]"""
import sys, json
from reduced import *
def actual(d, tol=1e-9, qmax=7):
    s, p = d['s'], d['p']; R = Reduced(s, p, d['L']); A, b = R.AB(np.array(d['x'])); c = A.sum(1); memo = {}
    def U(t):
        if t not in memo:
            f = np.ones(s)
            for u in t: f = f * U(u)
            memo[t] = A @ f
        return memo[t]
    q = {}
    for i in range(2, s + 1):
        k = 1
        while k < qmax and all(abs(gamma(t) * U(t)[i-1] / c[i-1] ** (k+1) - 1) * c[i-1] ** (k+1) < tol for t in trees(k + 1)): k += 1
        q[i] = k
    return {i: v for i, v in q.items() if v > 1}
if __name__ == "__main__":
    with open(sys.argv[2], 'w') as f:
        for l in open(sys.argv[1]):
            d = json.loads(l)
            if len(sys.argv) > 3 and d['s'] != int(sys.argv[3]): continue
            d['q'] = actual(d); f.write(json.dumps(d) + '\n'); print(d['s'], d['L'], list(d['q'].values()))
