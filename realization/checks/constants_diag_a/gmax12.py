"""gmax12.py (check A): bounds13.py restricts the increments to 2..12.  With its table (g + h <= 12), replacing an increment > 12 by 12
keeps every condition while k + 1 <= 14^2 + 3*14 + 1 = 239 (CHECK.md 3), so the restriction is exact for d_K, K <= 240 (orders p <= 481).
Test: least d_K with increments 2..12 and 2..100, stored12 table, K <= 300.   python3 -B gmax12.py BINARY"""
import sys
import mybounds as M
T = M.table(sys.argv[1], 'stored12', 12)
a = M.least(T, 5, 300, GMAX=12); b = M.least(T, 5, 300, GMAX=100)
diff = [K for K in a if a[K] != b[K]]
print('increments <= 12 vs <= 100: least d_K equal for all K <= 240:', all(a[K] == b[K] for K in range(5, 241)), ' first K that differs:', diff[:1], ' (values', [(K, a[K], b[K]) for K in diff[:3]], ')')
