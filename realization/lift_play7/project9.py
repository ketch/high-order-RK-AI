"""From a k = 10 play (build10.py output) make the k = 9 play: drop the stages that cut only level 10, restrict the other
functionals to P_9 (a stage of order 10 cutting [L, 10] with L <= 9 is a stage of order 9 cutting [L, 9] in the k = 9 game,
since W_x(9) lies in W_x(10)).  verify_quad.py ... k9 checks the result independently.
usage: python3 project9.py in.json out.json"""
import sys, json
Z = json.load(open(sys.argv[1]))
pat10 = [(10, 0), (1, 1), (2, 2), (3, 2), (3, 3), (4, 4), (4, 3), (5, 4), (5, 4), (6, 5), (6, 5), (7, 6), (7, 5), (8, 6), (7, 6),
         (8, 7), (9, 7), (8, 7), (9, 8), (9, 8), (10, 8), (9, 8), (10, 9), (10, 9), (10, 9), (10, 9), (10, 10), (10, 10), (10, 10),
         (10, 10), (10, 10)]
play = Z['results'][0]['k10']
assert len(play) == len(pat10)
k9 = [[x, min(H, 9), nu[:10]] for (x, H, nu), (H0, L) in zip(play, pat10) if L <= 9]
Z['results'][0]['k9'] = k9
json.dump(Z, open(sys.argv[2], 'w'))
print('k = 9 play with', len(k9), 'stages written')
