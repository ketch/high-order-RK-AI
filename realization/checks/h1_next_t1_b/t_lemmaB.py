import random, sys
import kx, spaces, lemmaB
for name in sys.argv[1:]:
    Wp = spaces.load('../../h1_t1/ex/%s.json' % name); U = spaces.load('../../h1_t1/ex/%s_U.json' % name)
    print(name, lemmaB.test(kx.Space(Wp), U))
