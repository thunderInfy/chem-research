# exact fractions only (standard library); reads the printed node lines
from fractions import Fraction as F
import sys
from math import floor
def load(d):
    p = {350: (F(-8, 7), None)}
    for n in d:
        for l in open(n):
            if l.startswith('node '):
                _, i, a, b = l.split(); p[int(i)] = (F(a), F(b))
    return p
p = load(sys.argv[1:])
star = {1418, 1490}
def lowest(x1, l1, x2, l2):
    # exact inf over [x1,x2] of (m R + b)/R^2, checked by all stationary candidates (no case table)
    m = (x2*x2*l2-x1*x1*l1)/(x2-x1); b = x1*x1*l1-m*x1
    c = [x1, x2]
    if m != 0 and x1 < -2*b/m < x2: c.append(-2*b/m)
    return min(((m*z+b)/z/z, z) for z in c)
for drop in (star, {1418}, set()):
    g = sorted(k for k in p if k not in drop)
    r = [(*lowest(F(a, 1000), p[a][0], F(c, 1000), p[c][0]), a, c) for a, c in zip(g, g[1:])]
    v, z, a, c = min(r)
    H = min(p[k][1] for k in g if p[k][1])       # C uses 0 as unused
    up = -1-v
    print(len(g), 'nodes, min in', a, c, 'at', float(z), 'D upper', float(up), 'ceil12', -floor(-up*10**12), 'D lower', float(-1-H), float(up+1+H))
    if not drop:
        for q in r: print(q[2], q[3], float(q[1]), float(q[0]))
        print('second lowest', float(sorted(r)[1][0]))
        print('0.174473950949<=', -1-H >= F(174473950949, 10**12), ' <=0.174699245288', up <= F(174699245288, 10**12))
print('left tail  -4+1/0.35 =', -4+1/F(35, 100), ' right tail >', float(-1-F(13, 120)-F(10, 400)), 'ok', -1-F(13, 120)-F(10, 400) > v and F(-8, 7) > v)
