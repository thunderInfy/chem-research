"""Small direct calculations in reciprocal coordinates. Run this file for tests.

Conventions and interface
-------------------------
All wave vectors (including k and cover vertices) are ROWS in the b basis.
D is the reciprocal Gram matrix divided by pi^2. Energies, including the
levels cutoff and both Schur thresholds, are in Ry. Only distance's K2
is divided by pi^2. Give integers, Fractions, decimal strings or high
precision reals. Decimal input denotes its finite value. For an mpf we
take its printed digits at working precision. Supply both signs of every
nonzero coefficient of v and s. Missing entries are zero.

Use kind = 'fcc' or 'hcp'. Wedges w are numbered from zero in the stated
order. u[g] is a row of r numbers. c[w][j][i] is a dict from exponent
triples to coefficients, or just a constant. xyz is a point of the unit
cube. At a collapsed coordinate use the supplied xyz even if c has no
single limiting value there. point(kind,w,xyz) gives k. Typical calls:

    hu(kind,v,u,c,w,xyz)         # g -> row of n values
    forms(kind,v,u,c,w,xyz)      # S,M,N in column order
    means(kind,v,u,c)            # wedges, zone, shares
    energy(kind,v,u,c,s)         # scalar B0
    operations(kind)             # list of dicts with T and chi
    density(kind,u,c)            # sigma, sym (both omit 0), sigma0
    distance(kind,sym,s,K2)      # distance and h_sum
    schur(kind,v,beta,X_far,X_near,points,T_J,k)
    cover(kind,w,m,m_z)          # m_z optional, defaults to m
    levels(kind,v,k,cutoff)      # G in matrix order and levels

The means keys are trace, defect2, residual2 in the order of the question.
extra=2 in means, density or energy raises every quadrature order by two.
sigma and sym include possible supports, even when some entries cancel.
The first mean uses the wedges alone with their volume shares. Only sym
adds the sign-weighted operations. chi is an integer triple e representing
(-1)^(g.e). T_J can be a dict of rows on J or a list in sorted J order.
E is in P order, A in I order, B in I by J order, W in J order. The empty
matrix has minimum None. A singular inverse is undefined. We require
X_near <= X_far. The algebraic Schur calculation also works outside the
convex hull, where the argument for the bound need not apply.
If the cutoff admits fewer than n+2 vectors, levels returns all of its
finite matrix's eigenvalues. The cutoff comparison precedes conversion
of the matrix to binary floats.

Geometry and operations
-----------------------
Inverting the direct Gram matrix gives D = 4 Gram(a)^(-1). In Cartesian
fcc units the reciprocal rows are (-1,1,1) and permutations, so lattice
points have all three coordinates of like parity. Signed permutations
preserve this lattice. In the chamber X>=Y>=Z>=0 the zone is cut out by
X<=1 and X+Y+Z<=3/2. Indeed for even lattice points the component bounds
give the bisector inequalities. For odd points first use the sum bound
for (1,1,1), then each increase by 2 in a magnitude increases half the
squared norm by at least 4 and the dot product by at most 2. The outer
faces are XUW and the quadrilateral K,L,U,W in cyclic order, split
along LW. Coning to zero gives the specified tetrahedra.

For hcp the basal reciprocal vectors have equal length and angle 60 deg.
The six shortest vectors are +/- b1,b2,b1-b2. Their bisectors give the
hexagon of circumradius |b1|/sqrt(3). Other basal vectors have squared
length at least 3|b1|^2, so impose no more cuts. The vertical factor is
independent. B has dot product |b1|^2/2 with both b1 and b1-b2 and is
their bisectors' intersection in the zone. A is the side midpoint. OAB
is the 30 degree sector between reflection axes. The twelve basal actions
and vertical reflection give 24 images. Determinants in reciprocal
coordinates give fractions of a zone, since a reciprocal cell has unit
coordinate volume. Normalizing these fractions gives the shares.

Every isometry has rows with Gram matrix D. We exhaust rows on the three
shells and check all pairings. Matching determinants force det T = +/-1.
The search counts 48 and 24, exhausting the geometric symmetries above.
For fcc the phase sum is 1. For hcp let t=(4,8,3)/12 in direct coordinates.
Multiplication by a sign character translates the unordered atom pair
by e/2 modulo 1. Thus Tt = +/-t + e/2 mod 1 suffices and is necessary
(Fourier coefficients determine a finite measure on the torus). Both
signs cannot give different e since 4t is not integral. We check all
bits and both signs. This fixes the character even on extinct reflections.

Integration, enumeration and cover
-----------------------------------
All frame products are expanded over the rationals in x,y,z,p with
p=pi^2. The normalized volume weights are 6 x^2 y and 2 x. We integrate
with a product of rational interpolatory rules, contracting each monomial
one axis at a time. On an axis of degree d, d+1 distinct nodes suffice:
each cardinal polynomial is integrated against a*t^(a-1) by the moments
a/(a+i). Increasing the number of nodes gives another exact rule. The
test also checks against direct moments. N uses the full support of HU.
For h sums only the final common scale involves pi.

In reciprocal units g_i^2 <= (D^-1)_ii gDg^t by the inner product
inequality. This gives finite boxes for every shell. For the Schur set
x_G >= |G|^2/2 - 2 max_i |k_i|^2 by completing the square. The levels
box uses the same inequality with k and the nonnegative |k|^2 term.

The grid is affine in ordered simplex coordinates (x,xy,xyz) or (x,xy)
and independent prism height z. Thus its step is in barycentric units,
not a uniform subdivision of the nonlinear parameter cube. In a unit
grid box (scaled by m), sort the fractional parts in decreasing order.
Its point is a convex combination of the successive corners obtained by
incrementing axes in this order, with weights the successive differences
from 1 through the sorted parts to 0. For ordered coordinates, equal
integer parts require earlier axes first on ties, so every corner is
ordered. Conversely an ordered chain stays inside. Strict order selects
one chain uniquely off the boundaries. This proves coverage and disjoint
interiors, also after taking products with the height intervals.

On a simplex the variance is sum t_i |k_i|^2 - |sum t_i k_i|^2. At a
maximum in the relative interior of any face, differentiating along its
edges makes the mean equidistant from the active corners. Solve for that
center in the face span and keep nonnegative weights. All faces including
singletons are tried. In a prism the two orthogonal variances add and
independent weights attain both maxima, with height variance h^2/4.
cover returns the exact coefficient max_over_pi2 as well as its scaled
value max, all cells, and one maximizing cell index and weights.

Bounds and numerical scope
--------------------------
For k in the convex hull of the supplied points, |G+k|^2 >= x_G. On
the complement Q of P, H-beta >= c_Q by the triangle inequality applied
to the sum of shifts v. Eliminating Q costs at most v_PQ v_QP/c_Q =
E/c_Q. Lowering the I diagonal gives the stated block matrix after
adding T_J T_J^t/2 on J. Positive A and nonnegative W then imply the
augmented full operator is nonnegative after subtracting beta. If T_J
has at most n columns, every (n+1)-space meets the kernel of that update
nontrivially, giving lambda_(n+1) >= beta by the variational principle.
The tests check the hypotheses numerically for examples only. They
also check definiteness by elimination just below and above the computed
smallest eigenvalues, independently of the plane rotations.

We use fractions and at least 80 decimal working digits (mpmath when
available, otherwise decimal with pi from the arctangent addition law).
Expect over 40 significant digits on well-scaled, well-conditioned
nonzero outputs. The tests repeat the examples at 110 digits, compare
at 55 decimal places relative to max(1, magnitude), and make independent
matrix and integral checks. No enclosures, general conditioning or
threshold separation guarantees, infinite spectrum computation, or
proof of a zone-wide gap is attempted. levels is a finite truncation,
the only binary float calculation. Its printed extra digits merely
display the stored value. Inputs are assumed real and even as specified.
"""

from contextlib import contextmanager
from decimal import Decimal, localcontext, getcontext
from fractions import Fraction as Q
from functools import lru_cache, wraps
from itertools import combinations, permutations, product
from math import isqrt, prod
from random import Random

try:
    from mpmath import mp
except ImportError:
    mp = None

O = (0, 0, 0)
axes = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))


def digits():
    return mp.dps if mp else getcontext().prec


@contextmanager
def precision(d):
    if mp:
        with mp.workdps(d):
            yield
    else:
        with localcontext() as ctx:
            ctx.prec = d
            yield


def accurate(fn):
    @wraps(fn)
    def call(*args, **kw):
        with precision(max(80, digits())):
            return fn(*args, **kw)
    return call


def q(x):
    if isinstance(x, float):
        raise TypeError("use rational or high precision input")
    if mp and isinstance(x, mp.mpf):
        return Q(str(x))
    return Q(x)


def real(x):
    typ = mp.mpf if mp else Decimal
    if isinstance(x, Q):
        return typ(x.numerator) / x.denominator
    return typ(str(x)) if isinstance(x, Decimal) and mp else typ(x)


def root(x):
    return mp.sqrt(x) if mp else real(x).sqrt()


@lru_cache(None)
def circle(d):
    if mp:
        return +mp.pi
    with precision(d + 10):
        def atan_inv(n):
            t = Decimal(1) / n
            s, i = Decimal(0), 1
            while s + t / i != s:
                s += t / i
                t /= -n*n
                i += 2
            return s
        p = 16 * atan_inv(5) - 4 * atan_inv(239)
    return +p


def pi():
    return circle(digits())


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def scale(a, t):
    return tuple(x*t for x in a)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def tr(a):
    return list(map(list, zip(*a)))


def mm(a, b):
    cols = tr(b)
    return [[dot(x, y) for y in cols] for x in a]


def ident(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def solve(a, b):
    n = len(a)
    t = [list(x)+list(y) for x, y in zip(a, b)]
    for i in range(n):
        j = max(range(i, n), key=lambda j: abs(t[j][i]))
        t[i], t[j] = t[j], t[i]
        p = t[i][i]
        if not p:
            raise ValueError("singular system")
        t[i] = [x/p for x in t[i]]
        for j in range(n):
            if j != i and t[j][i]:
                f = t[j][i]
                t[j] = [x-f*y for x, y in zip(t[j], t[i])]
    return [row[n:] for row in t]


def det(a):
    x, y, z = a
    return sum(x[i]*(y[i-2]*z[i-1]-y[i-1]*z[i-2]) for i in range(3))


@lru_cache(None)
def geometry(kind):
    a2 = Q(1369, 50)
    if kind == "fcc":
        gram = [[a2 * (1+int(i == j))/2 for j in range(3)] for i in range(3)]
        def rec(x, y, z):
            return tuple(Q(t, 8) for t in (y+z, x+z, x+y))
        L, K, W = rec(2,2,2), rec(3,3,0), rec(4,2,0)
        U, X = rec(4,1,1), rec(4,0,0)
        wedges = ((L,K,W), (L,U,W), (X,U,W))
        n = 1
    elif kind == "hcp":
        gram = [[a2,-a2/2,0], [-a2/2,a2,0], [0,0,8*a2/3]]
        wedges = (((Q(1,2),0,0), (Q(2,3),Q(-1,3),0), (0,0,Q(1,2))),)
        n = 2
    else:
        raise ValueError("unknown crystal")
    vol2 = det(gram)
    vol = Q(isqrt(vol2.numerator), isqrt(vol2.denominator))
    if vol**2 != vol2:
        raise ArithmeticError("irrational volume")
    D = [scale(row, 4) for row in solve(gram, ident(3))]
    return D, vol, wedges, n, [scale(row, Q(1,4)) for row in gram]


def volumes(kind):
    return [abs(det(w))/(6 if kind == 'fcc' else 2) for w in geometry(kind)[2]]


def shares(kind):
    a = volumes(kind)
    return [x/sum(a) for x in a]


def inner(kind, g, h):
    D = geometry(kind)[0]
    return sum(x*dot(row, h) for x, row in zip(g, D))


def norm(kind, g):
    return inner(kind, g, g)


def box(kind, limit):
    if limit < 0:
        return
    inv = geometry(kind)[4]
    guard = int(not isinstance(limit,(int,Q)))
    bounds = [isqrt(int(q(limit)*inv[i][i])) + guard for i in range(3)]
    yield from product(*(range(-b,b+1) for b in bounds))


@accurate
def point(kind, w, xyz):
    a, b, d = geometry(kind)[2][w]
    x, y, z = (t if isinstance(t, Poly) else q(t) for t in xyz)
    k = add(scale(a, x), scale(sub(b, a), x*y))
    return add(k, scale(sub(d,b), x*y*z) if kind == "fcc" else scale(d,z))


def transform(g, T):
    return tuple(dot(g, col) for col in zip(*T))


def operations(kind):
    D = geometry(kind)[0]
    pools = [[g for g in box(kind, row[i]) if norm(kind,g) == row[i]]
             for i, row in enumerate(D)]
    ans = []
    for T in product(*pools):
        if any(inner(kind,T[i],T[j]) != D[i][j] for i,j in combinations(range(3),2)):
            continue
        if kind == "fcc":
            chars = [O]
        else:
            t = (4,8,3)
            a = [dot(row,t) for row in T]
            chars = [e for e in product(range(2), repeat=3)
                     if any(all((x-s*y-6*z) % 12 == 0 for x,y,z in zip(a,t,e))
                            for s in (-1,1))]
        if len(chars) != 1:
            raise ArithmeticError("unexpected character count")
        ans.append(dict(T=list(map(list,T)), chi=chars[0]))
    return ans


class Poly:
    def __init__(self, a):
        self.a = {k:v for k,v in a.items() if v}

    def __add__(self, b):
        d = self.a.copy()
        for k,v in poly(b).a.items():
            d[k] = d.get(k,0) + v
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.a.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        d = {}
        b = poly(b)
        for i,x in self.a.items():
            for j,y in b.a.items():
                k = add(i,j)
                d[k] = d.get(k,0) + x*y
        return Poly(d)

    __rmul__ = __mul__


def poly(x):
    if isinstance(x, Poly):
        return x
    if isinstance(x, dict):
        return Poly({e+(0,):q(v) for e,v in x.items()})
    return Poly({O+(0,):q(x)})


xyz_vars = tuple(poly({e:1}) for e in axes)
p2 = Poly({O+(1,):Q(1)})


def at(f, xyz):
    x,y,z = map(q,xyz)
    return poly(sum(t*x**i*y**j*z**k for (i,j,k,_),t in poly(f).a.items()))


def value(f):
    d = poly(f).a
    if any(k[:3] != O for k in d):
        raise ValueError("free coordinates")
    if len(d) == 0 or all(k[3] == 0 for k in d):
        return d.get(O+(0,), Q(0))
    return sum(real(t)*(pi()**2)**k[3] for k,t in d.items())


@lru_cache(None)
def rule(a, n):
    nodes = [Q(2*j+1,2*n) for j in range(n)]
    weights = []
    for x in nodes:
        coeff = [Q(1)]
        for y in nodes:
            if x != y:
                coeff = [(u-y*v)/(x-y) for u,v in zip([0]+coeff,coeff+[0])]
        weights.append(sum(c*Q(a,a+i) for i,c in enumerate(coeff)))
    return tuple(zip(nodes,weights))


@lru_cache(None)
def moments(a, d, extra):
    if extra < 0:
        raise ValueError("negative extra order")
    nodes = rule(a, d+1+extra)
    return [sum(w*x**i for x,w in nodes) for i in range(d+1)]


def weights(kind):
    return (3,2,1) if kind == "fcc" else (2,1,1)


def integrate(f, kind, extra=0):
    d = poly(f).a
    if not d:
        return poly(0)
    tables = [moments(a,max(k[i] for k in d),extra)
              for i,a in enumerate(weights(kind))]
    out = {}
    for (i,j,k,l),v in d.items():
        key = O+(l,)
        out[key] = out.get(key,0) + v*tables[0][i]*tables[1][j]*tables[2][k]
    return Poly(out)


def rows(a):
    return [list(map(q,row)) for row in a]


def coefficients(kind, c, w, xyz=None):
    mat = [[poly(f) if xyz is None else at(f,xyz) for f in row] for row in c[w]]
    if not mat or any(len(row) != geometry(kind)[3] for row in mat):
        raise ValueError("wrong column count")
    return mat


def frame(u, C):
    if any(len(row) != len(C) for row in u.values()):
        raise ValueError("wrong frame size")
    return dict(zip(u, mm(rows(u.values()), C)))


def family(v):
    return {g:q(t) for g,t in v.items() if g != O and q(t)}


def apply_h(kind, v, U, k):
    v = family(v)
    V = {g:scale(row, p2*norm(kind,add(g,k))) for g,row in U.items()}
    for g,row in U.items():
        for h,t in v.items():
            a = add(g,h)
            V[a] = add(V.get(a, (0,)*len(row)),scale(row,t))
    return V


def uv(kind,v,u,c,w,xyz=None):
    C = coefficients(kind,c,w,xyz)
    U = frame(u,C)
    k = point(kind,w,xyz_vars if xyz is None else xyz)
    return U, apply_h(kind,v,U,k)


@accurate
def hu(kind,v,u,c,w,xyz):
    _,V = uv(kind,v,u,c,w,xyz)
    return {g:list(map(value,r)) for g,r in V.items() if any(f.a for f in r)}


def products(U,V,n):
    def cross(X,Y):
        return [[sum(row[i]*Y[g][j] for g,row in X.items())
                 for j in range(n)] for i in range(n)]
    return cross(U,U), cross(U,V), cross(V,V)


@accurate
def forms(kind,v,u,c,w,xyz):
    a = products(*uv(kind,v,u,c,w,xyz),geometry(kind)[3])
    return {k:[list(map(value,r)) for r in b] for k,b in zip(('S','M','N'),a)}


def trace(a):
    return sum(row[i] for i,row in enumerate(a))


def complement(S):
    return [[2*int(i == j)-x for j,x in enumerate(row)] for i,row in enumerate(S)]


def integrands(kind,v,u,c,w):
    n = geometry(kind)[3]
    S,M,N = products(*uv(kind,v,u,c,w),n)
    D = complement(S)
    return dict(trace=trace(mm(D,M)),
                defect2=trace(mm(S,S))-2*trace(S)+n,
                residual2=trace(N)-trace(mm(mm(M,D),M)))


@accurate
def means(kind,v,u,c,extra=0):
    a = shares(kind)
    data = [{k:integrate(f,kind,extra) for k,f in integrands(kind,v,u,c,i).items()}
            for i in range(len(a))]
    zone = {k:value(sum(t*d[k] for t,d in zip(a,data))) for k in data[0]}
    return dict(wedges=[{k:value(f) for k,f in d.items()} for d in data],
                zone=zone, shares=a)


def h_scale(kind):
    return 8/(real(geometry(kind)[1])*pi())


def h_square(kind,s):
    return sum((t*t/norm(kind,g) for g,t in family(s).items()),Q(0))


@accurate
def energy(kind,v,u,c,s,extra=0):
    t = means(kind,v,u,c,extra)['zone']['trace']
    a = h_square(kind,s)
    return 2*real(t) - h_scale(kind)*real(a)/2 if a else 2*t


def symmetrize(kind,s):
    ops = operations(kind)
    support = {transform(g,o['T']) for o in ops for g in s}
    return {g:sum(((-1)**(dot(g,o['chi']) % 2))*s.get(transform(g,o['T']),Q(0))
                  for o in ops)/len(ops) for g in sorted(support)}


@accurate
def density(kind,u,c,extra=0):
    G = list(u)
    R = rows(u.values())
    sig = {sub(g,h):Q(0) for g in G for h in G}
    for w,t in enumerate(shares(kind)):
        C = coefficients(kind,c,w)
        U = frame(u,C)
        S = mm(tr(list(U.values())),list(U.values())) if G else [
            [0]*geometry(kind)[3] for _ in range(geometry(kind)[3])]
        L = mm(mm(C,complement(S)),tr(C))
        L = [[2*t*value(integrate(f,kind,extra)) for f in row] for row in L]
        op = mm(mm(R,L),tr(R))
        for g,row in zip(G,op):
            for h,z in zip(G,row):
                sig[sub(g,h)] += z
    zero = sig.pop(O,Q(0))
    return dict(sigma=sig, sym=symmetrize(kind,sig), sigma0=zero)


@accurate
def distance(kind,sym,s,K2):
    r = {g:q(sym.get(g,0))-q(s.get(g,0)) for g in sym.keys() | s.keys()}
    limit = 4*q(K2)
    if limit < 0:
        raise ValueError("negative squared radius")
    a = sum((1/d for g in box(kind,limit) if 0 < (d:=norm(kind,g)) <= limit),Q(0))
    b = h_square(kind,r)
    return dict(distance=root(real(b)*h_scale(kind)) if b else Q(0),
                h_sum=real(a)*h_scale(kind) if a else Q(0))


def numeric(a):
    return [list(map(real,row)) for row in a]


def spectrum(a, sqrt, tol):
    """Diagonalize a real symmetric matrix by cyclic plane rotations."""
    a = [row[:] for row in a]
    n = len(a)
    size = max((abs(x) for row in a for x in row),default=0)
    for sweep in range(100):
        changed = False
        for i,j in combinations(range(n),2):
            x = a[i][j]
            if abs(x) <= size*tol:
                continue
            changed = True
            d = (a[j][j]-a[i][i])/2
            r = sqrt(d*d+x*x)
            t = x/(d+r if d >= 0 else d-r)
            c = 1/sqrt(1+t*t)
            s = t*c
            a[i][i] -= t*x
            a[j][j] += t*x
            a[i][j] = a[j][i] = 0
            for k in range(n):
                if k != i and k != j:
                    u,v = a[k][i],a[k][j]
                    a[k][i] = a[i][k] = c*u-s*v
                    a[k][j] = a[j][k] = s*u+c*v
        if not changed:
            return sorted(a[i][i] for i in range(n))
    raise ArithmeticError("rotation iteration did not converge")


def eigen(a):
    return spectrum(numeric(a),root,real(10)**(9-digits()))


def minimum(a):
    if not a:
        return None
    if all(not a[i][j] for i,j in combinations(range(len(a)),2)):
        return min((a[i][i] for i in range(len(a))),key=real)
    return eigen(a)[0]


def kinetic(d,shift=Q(0)):
    return real(d)*pi()**2 + real(shift) if d else shift


def vec(k):
    return tuple(map(q,k))


def vblock(v,G,H):
    return [[v.get(sub(g,h),Q(0)) for h in H] for g in G]


def minus(x,y):
    if not y:
        return x
    if isinstance(x,Q) and isinstance(y,Q):
        return x-y
    return real(x)-real(y)


@accurate
def schur(kind,v,beta,X_far,X_near,points,T_J,k):
    v = family(v)
    beta,far,near = map(q,(beta,X_far,X_near))
    b = sum(map(abs,v.values()),Q(0))
    cq = far-b-beta
    pts,k = list(map(vec,points)),vec(k)
    if not pts or near > far or cq <= 0:
        raise ValueError("need points, ordered thresholds and positive c_Q")
    r = 2*real(far)/pi()**2 + 4*real(max(norm(kind,h) for h in pts))
    x = {}
    for g in box(kind,r):
        t = norm(kind,g)+2*min(inner(kind,g,h) for h in pts)
        if real(kinetic(t)) < real(far):
            x[g] = t
    P = sorted(x)
    J = [g for g in P if real(kinetic(x[g])) < real(near)]
    I = sorted(set(P)-set(J))
    T = rows([T_J[g] for g in J] if isinstance(T_J,dict) else T_J)
    if len(T) != len(J) or len(set(map(len,T))) > 1:
        raise ValueError("need one row per J vector, all of the same length")
    # P to Q and back gives exactly the omitted intermediates of v^2.
    outside = sorted({add(g,h) for g in P for h in v} - set(P))
    R = vblock(v,P,outside)
    E = [[dot(a,d) for d in R] for a in R]
    ix = {g:i for i,g in enumerate(P)}

    def block(g,h):
        return v.get(sub(g,h),Q(0))-E[ix[g]][ix[h]]/cq

    A = [[kinetic(x[g],block(g,h)-beta) if g == h else block(g,h)
          for h in I] for g in I]
    B = [[block(g,h) for h in J] for g in I]
    W = []
    for g,t in zip(J,T):
        row = []
        for h,u in zip(J,T):
            y = block(g,h)+dot(t,u)*Q(1,2)
            row.append(kinetic(norm(kind,add(g,k)),y-beta) if g == h else y)
        W.append(row)
    if I and J and any(any(row) for row in B):
        if all(isinstance(z,Q) for row in A for z in row):
            cost = mm(tr(B),solve(A,B))
        else:
            cost = mm(tr(numeric(B)),solve(numeric(A),numeric(B)))
        W = [[minus(a,b) for a,b in zip(r,s)] for r,s in zip(W,cost)]
    return dict(P=P,J=J,I=I,b=b,c_Q=cq,E=E,A=A,B=B,W=W,
                min_A=minimum(A),min_W=minimum(W))


def chains(d,m):
    for offset in product(range(m),repeat=d):
        if any(x < y for x,y in zip(offset,offset[1:])):
            continue
        for order in permutations(range(d)):
            t = list(offset)
            corners = [tuple(t)]
            for j in order:
                t[j] += 1
                if j and t[j] > t[j-1]:
                    break
                corners.append(tuple(t))
            else:
                yield [scale(a,Q(1,m)) for a in corners]


def bary(corners,t):
    return tuple(dot(r,t) for r in zip(*corners))


def variance(kind,corners,t):
    k = bary(corners,t)
    return sum(w*norm(kind,sub(g,k)) for w,g in zip(t,corners))


def simplex_max(kind,corners):
    best = Q(-1)
    n = len(corners)
    for size in range(1,n+1):
        for face in combinations(range(n),size):
            a = corners[face[0]]
            edges = [sub(corners[j],a) for j in face[1:]]
            mat = [[2*inner(kind,x,y) for y in edges] for x in edges]
            u = [r[0] for r in solve(mat,[[norm(kind,x)] for x in edges])]
            t = [Q(0)]*n
            for j,z in zip(face,[1-sum(u)]+u):
                t[j] = z
            if min(t) >= 0:
                v = variance(kind,corners,t)
                if v > best:
                    best,weights_ = v,t
    return best, weights_


@accurate
def cover(kind,w,m,m_z=None):
    a,b,c = geometry(kind)[2][w]
    if m_z is None:
        m_z = m
    if m < 1 or m_z < 1:
        raise ValueError("need positive grid sizes")
    prism = kind == "hcp"
    basis = [a,sub(b,a)] if prism else [a,sub(b,a),sub(c,b)]
    cells, best = [],Q(-1)
    for chain in chains(len(basis),m):
        base = [bary(basis,t) for t in chain]
        r,t = simplex_max(kind,base)
        if prism:
            r += norm(kind,c)/(4*m_z**2)
            t = [z/2 for z in t]*2
        if r > best:
            best,idx,wt = r,len(cells),t
        if prism:
            for i in range(m_z):
                cells.append([add(g,scale(c,Q(j,m_z))) for j in (i,i+1) for g in base])
        else:
            cells.append(base)
    return dict(cells=cells,cell=idx,weights=wt,max_over_pi2=best,max=kinetic(best))


@accurate
def levels(kind,v,k,cutoff):
    from math import sqrt
    def exact(x):
        return Q(x) if isinstance(x,float) else q(x)
    k = tuple(map(exact,k))
    v = family({g:exact(x) for g,x in v.items()})
    cutoff = real(exact(cutoff))
    limit = 2*cutoff/pi()**2 + 4*real(norm(kind,k))
    diag = {}
    for g in box(kind,limit):
        a = real(kinetic(norm(kind,add(g,k))))
        if a <= cutoff:
            diag[g] = float(a)
    G = sorted(diag)
    H = [[diag[g] if g == h else float(v.get(sub(g,h),0)) for h in G] for g in G]
    n = geometry(kind)[3]+2
    return dict(G=G, levels=spectrum(H,sqrt,1e-16)[:n])


# Self-tests

def check(ok, label):
    if not ok:
        raise AssertionError(label)


def close(x,y,tol='1e-55'):
    if isinstance(x,dict):
        check(x.keys() == y.keys(),"different keys")
        for k in x:
            close(x[k],y[k],tol)
    elif isinstance(x,(list,tuple)):
        check(len(x) == len(y),"different lengths")
        for a,b in zip(x,y):
            close(a,b,tol)
    elif x != y:
        if isinstance(x,(int,Q)) and isinstance(y,(int,Q)):
            raise AssertionError((x,y))
        a,b = real(x),real(y)
        check(abs(a-b) <= real(tol)*max(1,abs(a),abs(b)),(a,b))


def example(kind):
    i,j,h = axes
    u = {O:[1,Q(1,12)], h:[Q(-1,10),1], i:[Q(1,8),Q(1,6)]}
    v = {scale(g,a):z for a in (1,-1) for g,z in [(h,Q(1,32)),(i,Q(-1,48))]}
    s = {scale(g,a):z for a in (1,-1) for g,z in [(i,Q(1,7)),(h,Q(1,9)),
                                                    (scale(h,2),Q(-1,20))]}
    if kind == "fcc":
        c = [[[{O:1,(2,0,0):Q(-w,50)}],[{j:Q(1,7),h:Q(-w,17)}]]
             for w in (1,2,3)]
        beta,far,near,T = 1,Q(12,5),1,[[2]]
    else:
        c = [[[{O:1,(2,0,0):Q(-1,50)}, {(1,1,0):Q(1,12)}],
              [{j:Q(1,7),h:Q(-1,17)}, {O:Q(9,10),(0,1,1):Q(-1,20)}]]]
        beta,far,near,T = Q(49,100),Q(13,10),Q(1,2),ident(2)
    xyz = (Q(1,5),Q(1,3),Q(1,4))
    k = point(kind,0,xyz)
    return dict(v=v,s=s,u=u,c=c,w=0,xyz=xyz,k=k,beta=beta,far=far,near=near,
                points=[O,k],T=T,K2=Q(75,1369),m=2,m_z=3,cutoff=3)


def compute(kind,e):
    v,s,u,c = (e[k] for k in ('v','s','u','c'))
    args = (kind,v,u,c,e['w'],e['xyz'])
    rho = density(kind,u,c)
    return dict(hu=hu(*args),forms=forms(*args),means=means(kind,v,u,c),
                energy=energy(kind,v,u,c,s),density=rho,
                distance=distance(kind,rho['sym'],s,e['K2']),
                schur=schur(kind,v,e['beta'],e['far'],e['near'],e['points'],e['T'],e['k']),
                cover=cover(kind,e['w'],e['m'],e['m_z']))


def test_zone(kind,ops):
    fcc = kind == 'fcc'
    count = 48 if fcc else 24
    check(len(ops) == count and sum(volumes(kind))*count == 1,"zone volume")
    check(shares(kind) == ([Q(3,8),Q(3,8),Q(1,4)] if fcc else [1]),"shares")
    if not fcc:
        a,b,_ = geometry(kind)[2][0]
        for g in (axes[0],sub(axes[0],axes[1])):
            check(norm(kind,b) == norm(kind,sub(b,g)),"hexagon corner")
        check(4*inner(kind,a,b)**2 == 3*norm(kind,a)*norm(kind,b),"sector angle")
    # The second entry tags the coefficient of sqrt(3).
    cos2 = [(2,0),(0,1),(1,0),(0,0),(-1,0),(0,-1)]
    cos2 += [scale(t,-1) for t in cos2]
    def phase(g):
        return (1,0) if fcc else cos2[dot(g,(4,8,3)) % 12]
    for op in ops:
        check(abs(det(op['T'])) == 1,"determinant")
        for g in product(range(3),range(3),range(4)):
            sign = (-1)**(dot(g,op['chi']) % 2)
            check(phase(transform(g,op['T'])) == scale(phase(g),sign),"phase")
    print(kind,"operations",len(ops),"zone fractions",*[str(x) for x in volumes(kind)],
          "shares",*[str(x) for x in shares(kind)],"OK")


def direct_mean(kind,f):
    return sum(real(t*prod(Q(a,a+i) for a,i in zip(weights(kind),k[:3])))
               * (pi()**2)**k[3] for k,t in poly(f).a.items())


def dense_h(kind,v,G,k):
    return [[real(v.get(sub(g,h),0)) if g != h else real(norm(kind,add(g,k)))*pi()**2
             for h in G] for g in G]


def test_forms(kind,e,out):
    v,u,c,k,xyz = (e[t] for t in ('v','u','c','k','xyz'))
    G = sorted(set(u) | {add(g,h) for g in u for h in v})
    def eval_c(f):
        if not isinstance(f,dict):
            return q(f)
        return sum(t*prod(x**i for x,i in zip(xyz,a)) for a,t in f.items())
    C = [[eval_c(f) for f in row] for row in c[0]]
    U = numeric(mm([u.get(g,[0]*len(C)) for g in G],C))
    H = dense_h(kind,v,G,k)
    V = mm(H,U)
    S,M,N = [mm(tr(U),Y) for Y in (U,V,mm(H,V))]
    close(out['hu'],{g:r for g,r in zip(G,V) if any(r)})
    close(out['forms'],dict(S=S,M=M,N=N))
    res = sum((a-b)**2 for r,s in zip(V,mm(U,M)) for a,b in zip(r,s))
    close(res,trace(N)-2*trace(mm(M,M))+trace(mm(mm(M,S),M)))
    test = dict(trace=trace(mm(complement(S),M)),residual2=res,
                defect2=sum((t-int(i==j))**2 for i,row in enumerate(S)
                            for j,t in enumerate(row)))
    for key,f in integrands(kind,v,u,c,0).items():
        z = sum(real(t*prod(x**i for x,i in zip(xyz,a[:3]))) * (pi()**2)**a[3]
                for a,t in poly(f).a.items())
        close(z,test[key])
    print("dense H, HU, S, M, N and direct residual OK")
    close(out['means'],means(kind,v,u,c,2))
    for w,r in enumerate(out['means']['wedges']):
        for key,f in integrands(kind,v,u,c,w).items():
            close(direct_mean(kind,f),r[key])
    print("means at degree + 1 and degree + 3 nodes, direct moments OK")


def test_density(kind,e,out):
    u,c = e['u'],e['c']
    rho = out['density']
    close(rho,density(kind,u,c,2))
    cos = (1,0,-1,0)
    sin = (0,1,0,-1)
    def phase(g):
        return dot((1,2,3),g) % 4
    total,local = Q(0),Q(0)
    for w,t in enumerate(shares(kind)):
        U = frame(u,coefficients(kind,c,w))
        V = list(U.values())
        S = mm(tr(V),V)
        D = complement(S)
        total += 2*t*value(integrate(trace(mm(D,S)),kind))
        for z in (cos,sin):
            a = [[sum(z[phase(g)]*row[i] for g,row in U.items())
                  for i in range(len(S))]]
            local += 2*t*value(integrate(mm(mm(a,D),tr(a))[0][0],kind))
    close(total,rho['sigma0'])
    vals = rho['sigma']
    vol = geometry(kind)[1]
    close(local/vol,(total+sum(cos[phase(g)]*x for g,x in vals.items()))/vol)
    check(sum(sin[phase(g)]*x for g,x in vals.items()) == 0,"imaginary density")
    check(h_square(kind,rho['sym']) <= h_square(kind,vals),"symmetry norm")
    close(symmetrize(kind,rho['sym']),rho['sym'])
    print("sigma0, density at (1/4,1/2,3/4), projection and h norm OK")
    def h(g):
        return 8*pi()/(real(vol)*real(norm(kind,g))*pi()**2)
    s = e['s']
    a = sum(h(g)*real(t)**2 for g,t in s.items())
    close(out['energy'],2*out['means']['zone']['trace']-a/2)
    b = sum(h(g)*real(rho['sym'].get(g,0)-s.get(g,0))**2
            for g in set(s) | set(rho['sym']))
    close(out['distance']['distance'],root(b))
    shell = [g for g in product(range(-4,5),repeat=3)
             if 0 < norm(kind,g) <= 4*e['K2']]
    close(out['distance']['h_sum'],sum(map(h,shell)))
    print("energy, distance and inclusive shell sum OK")


def test_minimum(a,mu):
    def positive(shift):
        t = numeric(a)
        for i,row in enumerate(t):
            row[i] -= shift
        while t:
            if t[0][0] <= 0:
                return False
            t = [[r[j]-r[0]*t[0][j]/t[0][0] for j in range(1,len(t))]
                 for r in t[1:]]
        return True
    gap = real("1e-50")*max(1,abs(real(mu)))
    check(positive(real(mu)-gap) and not positive(real(mu)+gap),"minimum eigenvalue")


def test_schur(kind,e,out,lev):
    d = out['schur']
    P,J,I = d['P'],d['J'],d['I']
    v,k,beta,T = e['v'],e['k'],e['beta'],e['T']
    cq = e['far']-sum(map(abs,v.values()))-beta
    check(cq > 0 and k in e['points'],"Schur hypotheses")
    def x(g):
        return min(real(norm(kind,add(g,h))-norm(kind,h))*pi()**2 for h in e['points'])
    for S,key in [(P,'far'),(J,'near')]:
        check(S == [g for g in product(range(-2,3),repeat=3) if x(g)<real(e[key])],
              "threshold set")
    def omitted(g,h):
        all_terms = sum(t*v.get(sub(sub(g,h),z),0) for z,t in v.items())
        inside = sum(v.get(sub(g,z),0)*v.get(sub(z,h),0) for z in P)
        return all_terms-inside
    close(d['E'],[[omitted(g,h) for h in P] for g in P])
    R = {g:row for g,row in zip(J,T)}
    L = I+J
    a = []
    for g in L:
        r = []
        for h in L:
            z = q(v.get(sub(g,h),0))-omitted(g,h)/cq
            if g in J and h in J:
                z += dot(R[g],R[h])*Q(1,2)
            z = real(z)
            if g == h:
                z += (real(norm(kind,add(g,k)))*pi()**2 if g in J else x(g))-real(beta)
            r.append(z)
        a.append(r)
    n = len(I)
    close(d['A'],[r[:n] for r in a[:n]])
    close(d['B'],[r[n:] for r in a[:n]])
    for _ in I:
        a = [[a[i][j]-a[i][0]*a[0][j]/a[0][0] for j in range(1,len(a))]
             for i in range(1,len(a))]
    close(d['W'],a)
    test_minimum(d['A'],d['min_A'])
    test_minimum(d['W'],d['min_W'])
    print("full convolution E, elimination on P and minimum eigenvalues OK")
    n = geometry(kind)[3]
    check(len(T[0]) <= n and d['min_A'] > 0 and d['min_W'] >= 0,"positivity")
    ref = eigen(dense_h(kind,v,lev['G'],k))
    close(lev['levels'],ref[:n+2],'1e-12')
    check(ref[n-1] < real(beta) <= ref[n] and lev['levels'][n] >= beta,"levels")
    print("positive A, W imply lambda_"+str(n+1),">=",str(beta),"and levels agree OK")


def test_cover(kind):
    rand = Random(712)
    for w,volume in enumerate(volumes(kind)):
        a = cover(kind,w,3,2)
        cells,r = a['cells'],a['max_over_pi2']
        fcc = kind == 'fcc'
        check(len(cells) == (27 if fcc else 18),"cell count")
        for cell in cells:
            vol = abs(det([sub(p,cell[0]) for p in cell[1:4]]))/(6 if fcc else 2)
            close(vol*len(cells),volume)
        close(variance(kind,cells[a['cell']],a['weights']),r)
        for _ in range(80):
            cell = rand.choice(cells)
            z = [rand.randrange(1,1000) for p in cell]
            t = [Q(b,sum(z)) for b in z]
            k = bary(cell,t)
            v = sum(b*norm(kind,p) for b,p in zip(t,cell))-norm(kind,k)
            check(0 <= v <= r,"random cover sample")
    print("cover volumes, maximizing weights and random points OK")


def display(x):
    if isinstance(x,dict):
        return '{'+', '.join(str(k)+' = '+display(t) for k,t in x.items())+'}'
    if isinstance(x,(list,tuple)):
        if isinstance(x,tuple) and all(isinstance(t,int) for t in x):
            return str(x)
        return '['+', '.join(map(display,x))+']'
    if isinstance(x,int) or x is None:
        return str(x)
    if not x:
        return '0'
    if isinstance(x,float):
        return format(x,'.24e')
    if mp:
        return mp.nstr(real(x),25,strip_zeros=False)
    return format(real(x),'.24e')


def report(name,result):
    print(name)
    for k,v in result.items():
        if isinstance(v,dict):
            print(" ",k)
            for a,b in v.items():
                print("   ",a,display(b))
        elif isinstance(v,list) and v and isinstance(v[0],(list,dict)):
            print(" ",k)
            for row in v:
                print("   ",display(row))
        else:
            print(" ",k,display(v))


def main():
    print("Arithmetic", "mpmath" if mp else "decimal", "and exact fractions")
    for kind in ("fcc","hcp"):
        with precision(80):
            e = example(kind)
            ops = operations(kind)
            test_zone(kind,ops)
            out = compute(kind,e)
            lev = levels(kind,e['v'],e['k'],e['cutoff'])
            test_forms(kind,e,out)
            test_density(kind,e,out)
            test_schur(kind,e,out,lev)
            test_cover(kind)
        with precision(110):
            close(out,compute(kind,e))
            print("80 and 110 digits agree to tolerance 1e-55 OK")
            print("\n",kind,"example")
            report("inputs",e)
            print("operations (T, character bits)")
            for op in ops:
                print(" ",op['T'],op['chi'])
            for name,data in out.items():
                if isinstance(data,dict):
                    report(name,data)
                else:
                    print(name,display(data))
            print("exact cover maximum / pi^2",out['cover']['max_over_pi2'])
            report("levels (binary floats)",lev)
            print()
    print("All checks passed")


if __name__ == '__main__':
    main()
