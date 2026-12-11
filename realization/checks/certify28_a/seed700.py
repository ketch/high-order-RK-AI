"""Run the earlier checker's b16.py (realization/checks/orders16_21_exact, FINDINGS 137) unchanged except that the midpoints of its
certified seed tableau (radius <= 7.4e-607) are written with 700 instead of 320 significant digits.
usage: python3 -B seed700.py REPO A16.pkl OUT.txt   (A16.pkl from a16.py of the same folder, 4000 bits)"""
import sys, os
repo, pkl, out = sys.argv[1:4]
d = os.path.join(repo, 'realization', 'checks', 'orders16_21_exact'); sys.path.insert(0, d)
src = open(os.path.join(d, 'b16.py')).read(); assert src.count('str(320, radius=False)') == 2
src = src.replace('str(320, radius=False)', 'str(700, radius=False)')
sys.argv = [os.path.join(d, 'b16.py'), pkl, os.path.join(repo, 'realization', 'one_more', 'order16_31', 'methods', 's31_p16_first.txt'), '4000', out]
exec(compile(src, sys.argv[0], 'exec'), {'__name__': '__main__', '__file__': sys.argv[0]})
