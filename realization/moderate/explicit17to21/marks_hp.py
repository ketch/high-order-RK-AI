"""python3 marks_hp.py K x1 x2 [x3] out.json: marks of the first parts K = 7, 8 with 135 digits (refine.marks_hp)"""
from refine import *
if __name__ == '__main__':
    mp.mp.dps = 145; K = int(sys.argv[1]); w, mk = marks_hp(K, [float(x) for x in sys.argv[2:-1]]); json.dump({'K': K, 'marks': [mp.nstr(x, 135) for x in mk]}, open(sys.argv[-1], 'x'))
