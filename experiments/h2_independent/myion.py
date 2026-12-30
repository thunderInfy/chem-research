# Independent H2+ levels: outward Taylor shooting of the separated ODEs, no matrices, nothing imported from /work programs.
# -(U F')' + (b^2 X^2 - 4 h X) F = beta F on X>1 ; (V G')' + b^2 Y^2 G = beta G on |Y|<1 ; b^2 = -2 h^2 E
# For the lowest separation constants the solution is node-free; bisection on "crosses zero or not" picks exactly that level.
import sys
from flint import arb, ctx, fmpq
ctx.prec = 220
def mid(x): return x.mid()
N = 170
def radial_sign(b2, h4, beta, Xmax):
    # returns True if the regular solution stays positive up to Xmax
    X0 = arb(1); f0 = arb(1); f1 = None
    while True:
        first = f1 is None
        U0 = X0*X0-1
        q0 = b2*X0*X0-h4*X0-beta; q1 = 2*b2*X0-h4
        if first:
            # 2(n+1)^2 f_{n+1} + n(n+1) f_n = q0 f_n + q1 f_{n-1} + b2 f_{n-2}
            c = [f0]
            for n in range(N):
                r = q0*c[n]-n*(n+1)*c[n]+(q1*c[n-1] if n > 0 else 0)+(b2*c[n-2] if n > 1 else 0)
                c.append(mid(r/(2*(n+1)**2)))
            s = arb(1)/2
        else:
            c = [f0, f1]
            for n in range(N):
                r = q0*c[n]-n*(n+1)*c[n]-2*X0*(n+1)**2*c[n+1]+(q1*c[n-1] if n > 0 else 0)+(b2*c[n-2] if n > 1 else 0)
                c.append(mid(r/(U0*(n+2)*(n+1))))
            s = mid((X0-1)*fmpq(2, 5))
        f = arb(0); g = arb(0)
        for n in reversed(range(len(c))):
            g = mid(g*s+f); f = mid(f*s+c[n])
        if f <= 0: return False
        if g > 0 and X0*X0*b2-h4*X0-beta > 0 and X0 > 2: return True   # growing in the classically forbidden region
        X0 = mid(X0+s); f0, f1 = f, g
        if X0 > Xmax: return True
def ang(b2, beta, par):
    # series in s = 1-Y, V = 2s - s^2 ; (V G_s)_s = (beta - b2 (1-s)^2) G ; value at s=1; True if node-free
    c = [arb(1)]
    for n in range(200):
        r = n*(n+1)*c[n]+(beta-b2)*c[n]+(2*b2*c[n-1] if n > 0 else 0)-(b2*c[n-2] if n > 1 else 0)
        c.append(mid(r/(2*(n+1)**2)))
    return sum(c) if par else sum(n*x for n, x in enumerate(c))  # odd: G(Y=0)>0 below level; even: dG/ds(Y=0)>0 below level
def bis(fn, lo, hi, k=105):
    assert fn(lo) and not fn(hi)
    for _ in range(k):
        m = mid((lo+hi)/2)
        if fn(m): lo = m
        else: hi = m
    return mid((lo+hi)/2)
def level(R, par):
    h = arb(R)/2; h4 = 4*h
    def gap(b):
        b2 = b*b
        br = bis(lambda t: radial_sign(b2, h4, t, 200), b2-h4-arb(1), b2+arb(40))
        # angular: -(VG')' - b2 Y^2 G = -beta G, mu=-beta lowest. Larger mu -> earlier node / turning.
        # odd: G(0)>0 below the level. even: G decreases away from maximum? use G'(Y=0): sign flips at the level
        ba = bis(lambda mu: ang(b2, -mu, par) > 0, -b2-1, arb(1+par))
        return br+ba
    # secant in b
    from math import sqrt
    b0 = mid(h*(arb(fmpq(156, 100)) if not par else arb(fmpq(11, 10)))); b1 = mid(b0*fmpq(101, 100))
    g0, g1 = gap(b0), gap(b1)
    for _ in range(9):
        b2_ = mid(b1-g1*(b1-b0)/(g1-g0)); b0, g0 = b1, g1
        b1 = b2_
        if abs(b1-b0) < arb(2)**-85: break
        g1 = gap(b1)
    return -b1*b1/(2*h*h)
if __name__ == '__main__':
    for a in sys.argv[1:]:
        for par in (0, 1):
            print(a, 'even' if par == 0 else 'odd', level(fmpq(*map(int, a.split('/'))), par).str(24, radius=False), flush=True)
