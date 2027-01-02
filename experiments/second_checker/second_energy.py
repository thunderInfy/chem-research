"""Independent ENERGY checker for SPEC.md, energies in Ry per cell.

RUN RECORD
argon-a.xz
sha256 a9e08ac5289eaf2450592aa3e70c130c2a0410bec509447e5aa61caeb7461f2b beta' = 3/5 nu = 59/100 threads used = 1
B0 [-5.1841193457958789933273,-5.1841193457958789933272]
eps <= 0.066387102550370 mu >= 0.289466984357191 mbar <= 1.651019565039327
q <= 0.000179264358787 R <= 7.992972279169021 a <= 0.947976938086750 c_K <= 2.492234066026769
tau <= 0.000227739201022 e <= 0.000045323598088 nu = 59/100
residual subtract <= 60.847906570071346 add <= 0.000000000000000
density subtract <= 0.000000000000000 add <= 0.450177589704539
lower = -66034844447555287/1000000000000000 = -66.034844447555287 Ry
upper = -2365561612201639/500000000000000 = -4.731123224403278 Ry
PROVED IF GAP
CPU 53.096 s, peak RSS 184076 KiB

diamond-a.xz
sha256 cb9d7773ede6c751d4dd397d6e40d3416745226a611cb867cbb944e25d2d05e2 beta' = 21/10 nu = 209/100 threads used = 1
B0 [10.4502355313450280202081,10.4502355313450280202082]
eps <= 0.220103632819534 mu >= 0.070132931143501 mbar <= 1.751027714224035
q <= 0.005166024597999 R <= 10.063742397413009 a <= 0.873808414342718 c_K <= 3.041699197117755
tau <= 0.000000813444732 e <= 0.000021546745836 nu = 209/100
residual subtract <= 382.568298240110930 add <= 0.000000000000000
density subtract <= 0.000000000000000 add <= 0.409725564785124
lower = -23258839947832017/62500000000000 = -372.141439165312272 Ry
upper = 10883337552676523/1000000000000000 = 10.883337552676523 Ry
PROVED IF GAP
CPU 38.927 s, peak RSS 184076 KiB

Both requested inputs completed. GAP is assumed for each hash and beta'
above, for every k in B and all w in (W) of SPEC 2.1. I chose nu=beta'-1/100
and used the same algorithm for both. The squared residual term in the
lower bound dominates both widths. The density term dominates the upper
correction in each case. Times and Linux peak RSS above are for ENERGY
alone, serial at nice 10. No other cases were provided or attempted.

Both passed the diagnostics before certification. high_test repeated the
scalar bounds at 400 bits, with additional alternate formulas at four
waves. An initial test incorrectly required a cosine series interval
to fit inside an exact zero. For exact zeros I checked containment of
zero in the high-precision series instead. point_test and cubesum passed
at (13/24,11/24,1/8) and (71/125,59/125,4/25) in units of u. These
check the individual projector norms including images and tail, F, M
and the residual norm against direct exact-projector evaluation with
the operator error applied to U. quadrature_test found disjoint first
wedge q intervals with nine and eight nodes along p for each input.
corrupt_test refused malformed inputs and gave UNKNOWN via H2 after
replacing a single coefficient by 32.
Use --tests-only for diagnostic runs, separately from certification.

AUDIT OF SPEC
* 4.2 uses Y*B^2Y and Y*A(1-YY*)AY with Y only in Dom A.
  As literal operator compositions they need not exist. I read them as
  (BY)*(BY) and (AY)*(1-YY*)AY. This proves the stated inequality
  with just the given domain assumption. Our Y even has finite support
  and Ht preserves finite support.
* 4.5 needs a measurability qualification for a general replacement Vt.
  Otherwise its energy integral need not exist (e.g. add the indicator
  of a nonmeasurable set times the identity). Here all replacements are
  piecewise polynomial, with a fixed ordering to resolve boundary ties.
* 4.10's image definitions and 4.15's equalities for the images are
  understood a.e., since boundary stabilizers need not fix the proposed
  orbitals. The displayed density average uses the inverse operation
  after reindexing. The character for the inverse on the image equals
  the forward one by D1 applied to both sine and cosine.
* 4.15 step 2's exact lambda_4 < nu is stronger than what H3 for Ht
  automatically gives. The displayed lambda_4 bound there is correct.
  I also check mu/(1+eps)>e to enforce step 2 itself.
* 4.12's use of pointwise Poisson summation for general weighted L2
  functions needs justification. Periodize exp(-ik.x) f on the cell.
  The translate norms are summable in L2 there by the Gaussian weight.
  Parseval and unfolding give the identity including every image,
  with absolute convergence by weighted Cauchy-Schwarz.
No other problems found in the parts used. I did not check GAP, the
unneeded 4.4, 4.6-8, 4.12 P1', 4.13, the sharper eigenvalue version of
the Taylor estimate, 2', rounded-polynomial/outside-zone/far-row options
of 4.14 or section 6's history. I take the model of section 1 as given.
The checker can return UNKNOWN for sizes beyond its implementation limits.

PROOF MAP
Software assumptions: ordinary CPython integer and Fraction semantics,
isqrt, struct, strict text decoding, ast.literal_eval, hashlib SHA256,
zipfile/CRC and lzma/XZ, and reliable hardware/OS. Single threaded. No
numeric library, compiled extension of my own, libm transcendental, or
floating-point test in the proof. Floats only for timing.

3.1-5: archive/npy/read check a restricted stored ZIP/NPY format,
metadata, lengths, shapes, finite exponents, ranges, stars, byte planes
and shifts. waves/order enumerate equal parities in the specified order.
2.1, 4.10 D1/D2 and Lemma 3: model/local/sign/extinct/density.
The even set D gives a character by linearity. The transformed sum of
coordinates is +/- (sum - 2 sum_D), giving D1. When cosine vanishes,
sine detects the character via the parity of sign flips. An odd flip
stabilizer then exists exactly with a zero coordinate (use the product
of coordinates otherwise). This proves D2 and the signed star average,
with equal multiplicities by orbit-stabilizer. The other stars transform
by the cosine or the sine rule. v is rounded once and checked in W.
Kinetic energy is invariant under simultaneous transport. The character
conjugates the convolution. Radial columns, the equally weighted vector
triple, and diamond's two real columns transform orthogonally with h
unchanged. Transport U,Vt,X as in 4.15, with X unchanged. This gives H4.
4.9, 3.5: geometry checks the sector, determinants, shares and radii
at all vertices (convex bounds). The two separating forms in 4.9 have
opposite signs on the indicated open tetrahedra by substitution. The
octant volume is (1.5^3 - 3*0.5^3)/6 = 1/2 by simplex subtraction,
so the volumes fill the zone. The Jacobian is |det| p^2 v.
4.11 D3: local checks the signs and geometric ratio. Enumerate parity
shells through N2, bound the structure factor by atom count. Two integer
coordinates leave at most two choices, and the count bound and bracket
each grow by at most (N+1)/N. Include the finite rounding sum in tau.

4.12 P1 and 4.14 Theorem 2 (trace variant), Lemma 2T: errors/model.
P1 follows by periodization, |x|^2+|x+R|^2 >= |R|^2/2 and weighted
Cauchy-Schwarz. The image count is <= (2 sqrt(2j)+1)^3 <= 57 j^2.
Use the original individual atom columns and bound squared operator
norm by squared Frobenius norm times max row sum of h. The real change
of columns preserves that sum of squares. Strict diagonal dominance
checks h>0. For Taylor order d the real exponential phase remainder is
<= |kap.x|^(d+1)/(d+1)! by integral remainder. P1 applies to that
remainder times each p_i at k0. errors uses radial Gamma(l+3/2)
moments (l here is total radial power), angular average 1/(2j+1) for s
and <= 3/(2j+3) for p by axial symmetry (perpendicular average
3/((2j+1)(2j+3))). The weighted radial integral gains the factor
(1-2 alpha r^2)^(-l-j-3/2), with positivity checked. j=0 bounds P*.
The retained cube includes the 2T sphere. Beyond it the sum of squared
column entries is Phi/Omega by 1.4, summing both channels or atoms.
errors checks b,y0,x0 and the log derivative bounds for Phi exp(by)
(nonincrease by differentiating each summand). Sum the majorizing
Gaussian on the whole reciprocal lattice by Gaussian Poisson, transform
(pi/b)^(3/2) exp(-|R|^2/(4b)), with the same 57 j^2 count. Disjoint
row errors add in squares. Expanding PhP* - Pt h Pt* gives dl(2P*+dl).
axis/Taylor differentiate the Gaussian by recurrence and multiply by
coordinate powers, retaining total degree d. The diamond phase is the
product of the three coordinate phases. No coefficient error is omitted.

Own arithmetic: I, iv, exp, pi, root and model. Integer floor/ceil,
integer square root, reduced Taylor with explicit tail, Machin's
identity (tan addition, alternating remainder), exact octant phases
using sqrt(2)/2. Poly/lincomb bound coefficient l1 errors by triangle
inequality and submultiplicativity: E*norm + norm*E + E*E plus a unit
per rounded coefficient. Per-axis degrees <=3 for bands, <=6 for F,
<=16 for M, <=26 for residual squares, well below radix 128. Poly.mean
and crossmean integrate monomials with 6/((i+3)(j+2)(k+1)) using
integer divisions or common denominators. Each moment has modulus <=1.
fixed_basis includes every convolution row. projection/contract sum
over the retained rows using separable products with telescoped errors.
polygram factors the two equal-parity cubes into three 1D Gram sums.
bands/wedge form F,M. residual uses the same trilinear corner interpolant
X throughout. Squaring the fixed part plus Pt h Pt*U uses all three
Gram blocks. means/density integrate the spin-weighted trial matrix
and accumulate all signed differences through 2K and all s through nq.
uniform/controls/bernstein/pd check H2/H3. The binomial theorem gives
the monomial conversion in bernstein. Nonnegative Bernstein weights
sum to one, so row sums with rounding loss bound norms everywhere.
Strict Schur pivots for -M_control minus loss and mu prove definiteness
by completion of squares, recursively scaling by a positive pivot.

4.1: local bounds theta uniformly by absolute summation. Complete
the Hartree square and use density mass 8. The bounded potentials
preserve the kinetic form domain and compact resolvent by bounded
perturbation. 4.5: errors and symmetry give uniform e. Trace positivity
and mean trace 4 cost 8e on taking infima. Min-max loses e on band 5.
4.2: for A=Ht-nu and Y=U S^(-1/2), uniform ensures full rank and
finite support. H1 follows only conditionally from GAP and beta>0.
The compression D of beta-A is >= delta. Exactly four eigenvalues are
positive for beta-A by min-max. In their basis, D <= Z*LZ forces
invertible Z. Inverse order, (BY)*(BY)>=Z*L^2 Z for B=beta-A and
positivity of traces of products give Tr D^-1 (BY)*(BY) >= Tr L.
Subtract D's trace to obtain the residual inequality.
4.3 A/B and 4.15: energy checks beta, eps, mu and uses uniform's mbar.
S^-1=1-F+F S^-1 F costs mbar*q/(1-eps) per spin by the trace norm.
A has four negative eigenvalues and the others positive, so their sum
bounds Tr A gamma below without pointwise trace constraints. In 4.2
project away Y, killing UX, and bound the remaining factors by 1/delta
and 1/(1-eps). For the upper state YY*, the positive difference from
U(1-F)U* has trace Tr F^2, costing <=2q at each Fourier shift by
unitarity. Both densities vanish beyond 2K. Apply the h-norm triangle
inequality and 4.1. energy combines all terms using outward bounds.
"""
import argparse, ast, collections, hashlib, io, itertools, lzma, math, os
import re, resource, struct, sys, time, zipfile
from fractions import Fraction as Q
from types import SimpleNamespace
from math import isqrt, comb, factorial
from itertools import product
from functools import lru_cache

def check(ok, why='failed check'):
    if not ok:
        raise ValueError(why)

def sq(m):
    return sum(x*x for x in m)

def waves(n):
    b=isqrt(n)
    for i in range(-b,b+1):
        t=isqrt(n-i*i)
        for j in range(-t+((i+t)%2),t+1,2):
            z=isqrt(n-i*i-j*j)
            for k in range(-z+((i+z)%2),z+1,2):
                yield i,j,k

def order(m):
    return sq(m),tuple((sum(m)-x)//2 for x in m)

def star(m):
    return tuple(sorted(map(abs,m),reverse=True))

def sign(m,dia):
    if not dia: return 1
    neg=sum(x<0 for x in m)
    s=sum(abs(x) for x in m if (x<0)!=(neg%2==1))
    check(s%2==0)
    return 1-2*((s//2)%2)

def extinct(m,dia):
    return dia and 0 in m and sum(m)%4==2

def npy(a):
    check(a[:8]==b'\x93NUMPY\x01\x00','npy version')
    n=10+struct.unpack_from('<H',a,8)[0]
    check(n%16==0 and n<=len(a) and a[n-1]==10,'npy alignment')
    h=a[10:n-1].decode('ascii')
    check('\n' not in h and '#' not in h and '\r' not in h)
    node=ast.parse(h.strip(),mode='eval').body
    check(type(node)==ast.Dict and len(node.keys)==3)
    d=ast.literal_eval(node)
    check(set(d)=={'descr','shape','fortran_order'} and d['fortran_order'] is False)
    t,s=d['descr'],d['shape']
    check(type(s)==tuple and all(type(x)==int and x>0 for x in s))
    if re.fullmatch('<U[1-9][0-9]*',t):
        size=int(t[2:])*4
    else: size={'<i8':8,'<f8':8,'|u1':1}[t]
    check(n+size*math.prod(s)==len(a),'payload length')
    return t,s,a[n:]

def archive(raw):
    # Strict subset of 3.1, one stream, stored ZIP, allowing NumPy ZIP64 local sizes.
    dec=lzma.LZMADecompressor(format=lzma.FORMAT_XZ,memlimit=512<<20)
    b=dec.decompress(raw,max_length=256<<20)
    check(dec.eof and not dec.unused_data,'xz or size limit')
    magic,d1,d2,c1,c2,size,start,comment=struct.unpack('<4s4H2IH',b[-22:])
    check(magic==b'PK\x05\x06' and d1==d2==comment==0 and c1==c2 and
          c1 in (10,11) and start+size==len(b)-22,'zip directory')
    out={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        off=0
        check(z.start_dir==start and len(z.infolist())==c1)
        for m in sorted(z.infolist(),key=lambda m:m.header_offset):
            name=m.orig_filename
            check(re.fullmatch('[a-z0-9]+[.]npy',name) and name[:-4] not in out)
            check(m.header_offset==off and m.compress_type==m.flag_bits==m.volume==0 and
                  m.file_size==m.compress_size and not m.extra and not m.comment)
            magic,ver,flags,method,_,_,crc,l,r,n,x=struct.unpack_from('<4s5H3I2H',b,off)
            check(magic==b'PK\x03\x04' and flags==method==0 and crc==m.CRC and n==len(name))
            off+=30+n
            if x:
                check(x==20 and l==r==0xffffffff and struct.unpack_from('<HHQQ',b,off)==
                      (1,16,m.file_size,m.file_size))
            else: check(l==r==m.file_size)
            off+=x+m.file_size
            out[name[:-4]]=npy(z.read(m))
        check(off==start)
    return out

def read(raw):
    f=archive(raw)
    def take(key,t,s):
        a,b,p=f.pop(key)
        check(a==t and b==s,'type/shape '+key)
        if t=='<i8': return struct.unpack('<%dq'%math.prod(s),p)
        return p
    def scalar(k,low,stop):
        x,=take(k,'<i8',())
        check(low<=x<stop,k)
        return x
    def planes(k,n):
        p=take(k,'|u1',(8,n))
        for i in range(n):
            z=int.from_bytes(p[i::n],'little')
            yield (z>>1)^-(z&1)
    t=f['crystal'][0]
    check(t.startswith('<U'))
    label=take('crystal',t,()).decode('utf-32le').rstrip('\0')
    check(label in ('ar','diamond'))
    dia=label=='diamond'
    nk=scalar('nk',1,100000)
    nq=scalar('nq',3,8000)
    r=scalar('columns',1,1000)
    check(nk<=120 and nq<=1200 and r<=48,'beyond checker resource limits')
    G=sorted(waves(nk),key=order)
    groups={}
    for m in sorted(waves(nq),key=order)[1:]:
        groups.setdefault(star(m),[]).append(m)
    if dia:
        groups=dict(sorted(groups.items(),key=lambda kv:(sq(kv[0]),kv[0])))
        check(tuple(itertools.chain(*groups))==take('stars','<i8',(len(groups),3)),'stars')
    s={}
    for key,z in zip(groups,planes('s',len(groups))):
        check(abs(z)<2**62 and (not extinct(key,dia) or z==0),'s range or extinction')
        s[key]=Q(z,2**56)
    shift=take('shift','<i8',(r,))
    check(all(0<=x<=34 for x in shift),'shift')
    u=list(planes('u',r*len(G)))
    B=[[u[j*len(G)+i]<<shift[j] for j in range(r)] for i in range(len(G))]
    check(all(abs(x)<=2**35 for row in B for x in row),'shifted u')
    wedges=[]
    for name in ('c0','c1','c2'):
        shape=f[name][1]
        check(len(shape)==5 and shape[3:]==(4,r) and all(1<=i<=64 for i in shape[:3]))
        check(max(shape[:3])<=4,'degree resource limit')
        p=take(name,'<f8',shape)
        def decode(z):
            e=(z>>52)&2047
            check(e!=2047,'nonfinite coefficient')
            m=(z%2**52+(2**52 if e else 0))*(-1 if z>>63 else 1)
            return Q(m*2**max(e-1075,0),2**max(1075-max(1,e),0))
        wedges.append((shape[:3],[decode(x) for x, in struct.iter_unpack('<Q',p)]))
    check(not f,'extra fields')
    return SimpleNamespace(**{k:v for k,v in locals().items()
                              if k in 'label dia nk nq r G groups s B wedges'.split()})

# Fixed-point endpoints. All conversions and divisions round out by integer division.
def precision(bits):
    global S, BITS
    BITS=bits
    S=1<<bits
precision(176)

class I:
    __slots__='l','h'
    def __init__(self,l,h):
        self.l,self.h=l,h
    def __add__(a,b):
        if type(b)!=I: b=iv(b)
        return I(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a): return I(-a.h,-a.l)
    def __sub__(a,b): return a+-b
    def __rsub__(a,b): return -a+b
    def __mul__(a,b):
        if type(b)==int:
            return I(a.l*b,a.h*b) if b>=0 else I(a.h*b,a.l*b)
        if type(b)!=I: b=iv(b)
        p=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h)
        return I(min(p)>>BITS,-(-max(p)>>BITS))
    __rmul__=__mul__
    def __truediv__(a,b):
        if type(b)==int and b>0: return I(a.l//b,-(-a.h//b))
        b=iv(b)
        check(b.l>0,'nonpositive denominator')
        return a*I(S*S//b.h,-(-S*S//b.l))
    def __rtruediv__(a,b): return iv(b)/a
    def __pow__(a,n):
        check(type(n)==int and n>=0)
        r=iv(1)
        while n:
            if n&1: r=r*a
            n>>=1
            if n: a=a*a
        return r
    def mag(a): return max(-a.l,a.h)
    def up(a): return Q(a.h,S)
    def lo(a): return Q(a.l,S)
    def mid(a): return (a.l+a.h)//2
    def widen(a,t): return I(a.l-t,a.h+t)
    def __repr__(a): return '['+fmt(a.lo(),False,22)+','+fmt(a.up(),True,22)+']'

def fmt(x,up=True,d=15):
    v=Q(x)*10**d
    z=-((-v)//1) if up else v//1
    return ('-' if z<0 else '')+str(abs(z)//10**d)+'.'+str(abs(z)%10**d).zfill(d)

def iv(x):
    if type(x)==I: return x
    if type(x)==int: return I(x*S,x*S)
    z=Q(x)*S
    return I(z//1,-(-z//1))

def root(x):
    a=iv(x)
    check(a.l>=0,'sqrt domain')
    return I(isqrt(a.l*S),isqrt(a.h*S)+1)

def exp(x):
    # reduce to |y|<=1/8 then Taylor through n with absolute tail <=2*(1/8)^(n+1)/(n+1)!
    x=iv(x)
    k=max(0,(8*x.mag()).bit_length()-BITS)
    y=x/(1<<k)
    check(y.mag()*8<=S)
    n=1
    while factorial(n+1)*8**(n+1)<2*S: n+=1
    a=iv(1)
    for i in range(n,0,-1): a=1+y*a/i
    a=a.widen(1)
    for i in range(k): a=a*a
    return a

def pi():
    # Machin via tan addition, angles in the first quadrant. Alternating series.
    def atan(q):
        a=iv(0)
        j=0
        while True:
            d=q**(2*j+1)*(2*j+1)
            if d>S: return a.widen(1)
            a+=iv((-1)**j)/d
            j+=1
    return 16*atan(5)-4*atan(239)

def model(data):
    dia=data.dia
    if dia:
        a=Q('3.566810')/Q('0.529177210903')
        Z,r,C,D,r0,r1=map(Q,('4','.34883045','-8.51377110','1.22843203','.30455321','0'))
        h=[[Q('9.52284179')*2,0],[0,Q('9.52284179')*2]]
    else:
        a=Q('10.04')
        Z,r,C,D,r0,r1=map(Q,('8','.4','-7.1','0','.31738081','.35161921'))
        h=[[0]*5 for _ in range(5)]
        h[0][:2]=map(Q,('20.49897398','-4.33969044'))
        h[1][:2]=map(Q,('-4.33969044','11.20503254'))
        for i in range(2,5): h[i][i]=Q('9.95760202')
    check(all(row[i]>sum(map(abs,row))-row[i] for i,row in enumerate(h)),'h positivity')
    hn=max(sum(map(abs,row)) for row in h)
    om=a**3/4
    p=pi()
    u=2*p/a
    u2=u*u
    c=root(2)/2
    cos=[iv(1),c,iv(0),-c,iv(-1),-c,iv(0),c]
    f0=root(8*p*root(p)*r0**3/om)
    f1=root(16*p*root(p)*r1**5/om)*u
    return SimpleNamespace(**locals())

def ion(m,N):
    y=m.u2*N
    x=y*m.r**2
    return (2/m.om)*exp(-x/2)*(-4*m.p*m.Z/y+
            (2*m.p)*root(2*m.p)*m.r**3*(m.C+m.D*(3-x)))

def hartree(m,N):
    return 8*m.p/(m.om*m.u2*N)

def local(m):
    d=m.data
    check(m.Z>0 and m.D>=0 and m.C+3*m.D<=0)
    v={}
    H={}
    V={}
    w0={}
    tau0=0
    sn=iv(0)
    rounding=0
    for key,pts in d.groups.items():
        N=sq(key)
        H.setdefault(N,hartree(m,N))
        V[key]=ion(m,N)*(2*m.cos[sum(key)%8] if d.dia else 1)
        z=d.s[key]
        w=V[key]+H[N]*z
        w0[key]=w
        # nearest, ties up, on one star; the SPEC midpoint option
        b=((w.l+w.h)*(1<<56)+S)//(2*S)
        err=(w-Q(b,2**56)).mag()
        check(err*2**56<=S and (not extinct(key,d.dia) or b==0),'v rounding')
        rounding=max(rounding,err)
        tau0+=err*len(pts)
        sn+=len(pts)*H[N]*z*z
        for g in pts: v[g]=sign(g,d.dia)*b
    n=max(d.nq,1100)
    counts=collections.Counter(sq(g) for g in waves(n) if sq(g)>d.nq)
    part=sum(c*(-ion(m,j)) for j,c in counts.items())
    rho=exp(-m.u2*m.r**2/2)*Q((n+1)**2,n*n)
    check(rho.h<S)
    far=-ion(m,n+1)*2*(2*root(n+1)+1)**2/(1-rho)
    tail=(1+d.dia)*(part+far)
    tau=Q(tau0+tail.h,S)
    return SimpleNamespace(**locals())

DEG=5
CENTER=(Q(1,2),Q(1,4),Q(0))
O=(0,0,0)
L=(Q(1,2),)*3
W=(1,Q(1,2),0)
VERT=((L,(Q(3,4),Q(3,4),0),W),(L,(1,Q(1,4),Q(1,4)),W),
      ((1,0,0),(1,Q(1,4),Q(1,4)),W))
SHARES=(Q(3,8),Q(3,8),Q(1,4))

def geometry():
    for share,tri in zip(SHARES,VERT):
        for x,y,z in (O,)+tri:
            check(1>=x>=y>=z>=0 and x+y+z<=Q(3,2))
            check(sq((x,y,z))<=Q(5,4) and sq([x-Q(1,2),y-Q(1,4),z])<=Q(5,16))
        a,b,c=tri
        det=sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))
        check(abs(det)*2==share,'volumes')
    check(sum(SHARES)==1)

def errors(m):
    # P1 on individual columns (before the real change of basis).
    # Integral of z^(2j) p_i^2 from radial Gamma(L+3/2) and angular mean.
    # For p use the maximal angular factor (aligned with z).
    alpha=1/(4*max(m.r0,m.r1)**2)
    t=exp(-alpha*m.a**2/4)
    sig=57*t*(1+t)/(1-t)**3
    cols=[(m.r0,0,False)]*2 if m.dia else [
        (m.r0,0,False),(m.r0,2,False)]+[(m.r1,1,True)]*3
    def moment(col,j,weighted):
        r,l,p=col
        b=1-2*alpha*r*r if weighted else Q(1)
        check(b>0)
        angular=Q(3,2*j+3) if p else Q(1,2*j+1)
        radial=math.prod(Q(2*l+3+2*i,2)*r*r for i in range(j))
        return angular*radial/(root(b)*b**(l+1+j))
    images=[sig*moment(col,0,True) for col in cols]
    def total(j):
        return sum(moment(col,j,False)+sig*moment(col,j,True) for col in cols)
    rho2=5*m.u2/16
    A=m.hn*total(DEG+1)*rho2**(DEG+1)/factorial(DEG+1)**2
    Pstar=root(m.hn*total(0))
    # Keep a cube containing this sphere. Use 2T with h norm bounded by max row sum.
    kmax=m.u*root(5)/2
    cut=2
    while True:
        Kp=m.u*cut
        y=(Kp-kmax)**2
        x=y*m.r0**2
        if x.l>=54*S: break
        cut+=1
    b=3/(2*y)
    check(Kp.l>kmax.h and 0<b.l and b.h<iv(m.r0**2).l)
    phi=8*m.p*root(m.p)*m.r0**3*exp(-x)
    if m.dia: phi=2*phi
    else:
        check(x.l>3*S and (2*m.r0**2/(x-3)).h<(m.r0**2-b).l and
              (1/y).h<(m.r1**2-b).l)
        phi=phi*(1+4*(3-x)**2/15)+16*m.p*root(m.p)*m.r1**5*y*exp(-m.r1**2*y)
    t1=exp(-m.a**2/(8*b))
    T1=57*t1*(1+t1)/(1-t1)**3
    rawtail=phi*exp(b*y)*(m.p/b)*root(m.p/b)*(1+T1)/(2*m.p)**3
    Bt=m.hn*rawtail
    dl=root(A+Bt)
    e=(dl*(2*Pstar+dl)).up()
    return SimpleNamespace(**locals())

def direct(m,g,k):
    # k in units of u
    q=[x+y for x,y in zip(g,k)]
    y=m.u2*sq(q)
    x=m.r0**2*y
    a=m.f0*exp(-x/2)
    if m.dia:
        return [a*root(2)*m.cos[(sum(g)-i)%8] for i in (0,2)]
    b=m.f1*exp(-m.r1**2*y/2)
    return [a,a*(3-x)*2/root(15)]+[b*z for z in q]

def axis(m,r,g,i,d=DEG):
    # Taylor of exp(-b(z+t)^2/2), (z+t)*exp and (z+t)^2*exp.
    z=g+CENTER[i]
    b=m.u2*r**2
    a=[exp(-b*z*z/2)]
    for j in range(1,d+1):
        a.append(-b*(z*a[-1]+(a[-2] if j>1 else 0))/j)
    def mulz(a): return [z*x+(a[j-1] if j else 0) for j,x in enumerate(a)]
    p=mulz(a)
    return a,p,mulz(p)

def triples(d):
    return [(i,j,k) for i in range(d+1) for j in range(d+1-i) for k in range(d+1-i-j)]

class Taylor:
    # Each column = sum of rank-one tensors over the three integer coordinates.
    # For diamond cos/sin use real and imaginary parts of the product of
    # exp(i*pi*m_i/4). Each term = (prefactor, (axis keys ...)).
    def __init__(self,m,cut,deg=DEG):
        self.cut,self.deg=cut,deg
        self.idx=triples(deg)
        self.col=[]
        self.tab={}
        self.m=m
        def term(f,orders=O,r=m.r0,phase=None):
            keys=[]
            for i,j in enumerate(orders):
                ph=None if phase is None else phase[i]
                key=i,j,r,ph
                keys.append(key)
                if key not in self.tab:
                    t={}
                    for g in range(-cut,cut+1):
                        a=axis(m,r,g,i,deg)[j]
                        if ph!=None: a=[v*m.cos[(g-2*ph)%8] for v in a]
                        t[g]=a
                    self.tab[key]=t
            return f,tuple(keys)
        if m.dia:
            for i in (0,1):
                self.col.append([term(root(2)*m.f0*(-1)**(sum(ph)//2),phase=ph)
                                 for ph in product(range(2),repeat=3) if sum(ph)%2==i])
        else:
            unit=[tuple(int(i==j) for j in range(3)) for i in range(3)]
            self.col.append([term(m.f0)])
            a=m.f0*2/root(15)
            self.col.append([term(3*a)]+[term(-a*m.r0**2*m.u2,tuple(2*x for x in v)) for v in unit])
            self.col.extend([[term(m.f1,v,m.r1)] for v in unit])
    def coefficients(self,g):
        check(max(map(abs,g))<=self.cut)
        return [[sum(f*math.prod(self.tab[key][x][a] for key,x,a in zip(keys,g,t))
                     for f,keys in col) for t in self.idx] for col in self.col]
    def point(self,g,k):
        if max(map(abs,g))>self.cut: return [iv(0)]*len(self.col)
        mon=[math.prod((x-y)**i for x,y,i in zip(k,CENTER,t)) for t in self.idx]
        return [sum(a*b for a,b in zip(col,mon)) for col in self.coefficients(g)]

def scaled(n,bits):  # n*2^-bits
    if bits<=BITS: return I(n<<(BITS-bits),n<<(BITS-bits))
    s=bits-BITS
    return I(n>>s,-(-n>>s))

def fixed_basis(m,loc):
    # Block order B, |m|^2 B, m_1 B, m_2 B, m_3 B, vB.
    # First five blocks in units 2^-34. Last in units 2^-90.
    d=m.data
    r=d.r
    short={}
    long={}
    for g,row in zip(d.G,d.B):
        short[g]=[x*z for z in (1,sq(g),*g) for x in row]
        for (x,y,z),a in loc.v.items():
            if not a: continue
            p=g[0]+x,g[1]+y,g[2]+z
            w=long.get(p)
            if w is None: w=long[p]=[0]*r
            for i,b in enumerate(row): w[i]+=a*b
    A=list(zip(*short.values()))
    V=list(zip(*(long.get(g,[0]*r) for g in short)))
    T=list(zip(*long.values())) if long else [()]*r
    def dots(a,b,n):
        return [[scaled(sum(map(int.__mul__,x,y)),n) for y in b] for x in a]
    aa=dots(A,A,68)
    av=dots(A,V,124)
    vv=dots(T,T,180)
    gram=[a+b for a,b in zip(aa+list(map(list,zip(*av))),av+vv)]
    return SimpleNamespace(short=short,long=long,gram=gram)

def contract(t,keys,rows,bits):
    # Exact integer contraction against midpoint tensor. Enlarge for the three
    # input errors via a telescoping sum times max column l1 norm.
    a={g:w for g,w in rows.items() if max(map(abs,g))<=t.cut}
    if not a: return None
    r=len(next(iter(a.values())))
    norm=max(map(sum,(map(abs,x) for x in zip(*a.values()))))
    size=1
    err=0
    for axisno,key in enumerate(keys):
        tab=t.tab[key]
        M=max(z.mag() for vec in tab.values() for z in vec)
        E=max(z.h-z.mid() for vec in tab.values() for z in vec)
        err=err*M+size*E
        size*=M
        center={g:[z.mid() for z in vec] for g,vec in tab.items()}
        b={}
        for idx,w in a.items():
            g=idx[0]
            for i in range(t.deg+1-sum(idx[3-axisno:])):
                c=center[g][i]
                if not c: continue
                dest=idx[1:]+(i,)
                v=b.get(dest)
                if v is None: b[dest]=[c*x for x in w]
                else:
                    for j,x in enumerate(w): v[j]+=c*x
        a=b
    den=bits+3*BITS
    loss=scaled(norm*err,den).h
    return [[scaled(x,den).widen(loss) for x in a.get(i,[0]*r)] for i in t.idx]

def projection(t,basis):
    r=t.m.data.r
    result=[]
    for col in t.col:
        arr=[[iv(0)]*(6*r) for _ in t.idx]
        for f,keys in col:
            for rows,bits,offset in [(basis.short,34,0),(basis.long,90,5*r)]:
                b=contract(t,keys,rows,bits)
                if b is not None:
                    for a,row in zip(arr,b):
                        for j,x in enumerate(row): a[offset+j]+=x*f
        result.append(list(map(list,zip(*arr))))
    return result

def polygram(t):
    # sum over both parity cubes. 1D Gram tables replace any row truncation.
    @lru_cache(None)
    def pair(k1,k2,i,j,p):
        return sum(t.tab[k1][g][i]*t.tab[k2][g][j] for g in range(-t.cut,t.cut+1) if g%2==p)
    def entry(a,b):
        out=collections.defaultdict(lambda:iv(0))
        for f,ka in a:
            for g,kb in b:
                for p in (0,1):
                    v=[[ [pair(x,y,i,j,p) for j in range(t.deg+1)] for i in range(t.deg+1)]
                       for x,y in zip(ka,kb)]
                    pref=f*g
                    for i,j,k in t.idx:
                        for l,n,o in t.idx:
                            out[i+l,j+n,k+o]+=pref*v[0][i][l]*v[1][j][n]*v[2][k][o]
        return out
    return {(i,j):entry(t.col[i],t.col[j]) for i in range(len(t.col)) for j in range(i+1)}

# Polynomials on [0,1]^3. p.c stores integer numerators over S; p.err/S
# bounds the l1 norm of all coefficient errors. No degree truncation.
STRIDE=128
def pack(i,j,k): return (i*STRIDE+j)*STRIDE+k
def unpack(e): return e//STRIDE**2,e//STRIDE%STRIDE,e%STRIDE
def ceilshift(x): return -(-x>>BITS)

class Poly:
    __slots__='c','err','norm'
    def __init__(self,c,err=0):
        self.c=c
        self.err=err
        self.norm=sum(map(abs,c.values()))
    def __neg__(p): return Poly({i:-a for i,a in p.c.items()},p.err)
    def __add__(p,q):
        if type(q)!=Poly: q=constant(q)
        a=p.c.copy()
        for j,x in q.c.items(): a[j]=a.get(j,0)+x
        return Poly(a,p.err+q.err)
    __radd__=__add__
    def __sub__(p,q): return p+-q
    def __rsub__(p,q): return -p+q
    def __mul__(p,q):
        if type(q)==int: return Poly({i:a*q for i,a in p.c.items()},p.err*abs(q))
        if type(q)!=Poly: q=constant(q)
        err=ceilshift(p.err*(q.norm+q.err)+p.norm*q.err)
        out={}
        for i,x in p.c.items():
            if x:
                for j,y in q.c.items():
                    if y: out[i+j]=out.get(i+j,0)+x*y
        return Poly({i:x>>BITS for i,x in out.items() if x>>BITS},err+len(out))
    __rmul__=__mul__
    def at(p,point):
        a=iv(0)
        for key,x in p.c.items():
            a+=I(x,x)*math.prod(t**n for t,n in zip(point,unpack(key)))
        return a.widen(p.err)
    def corner(p,b):
        x=sum(x for i,x in p.c.items() if all(a or n==0 for a,n in zip(b,unpack(i))))
        return I(x,x).widen(p.err)
    def mean(p):
        # 6p^2 v, hence the moments below. One integer division per term.
        a=0
        for key,x in p.c.items():
            i,j,k=unpack(key)
            a+=6*x//((i+3)*(j+2)*(k+1))
        return I(a-p.err,a+len(p.c)+p.err)
    def diff(p,q):
        a=p-q
        return a.norm+a.err

def constant(v):
    a=iv(v)
    return Poly({0:a.mid()},a.h-a.mid())

def lincomb(polys,coefs):
    # Sum with a single truncation after accumulation
    out={}
    e=0
    for p,c in zip(polys,coefs,strict=True):
        c=iv(c)
        m=c.mid()
        e+=p.norm*(c.h-m)+p.err*c.mag()
        if m:
            for i,x in p.c.items():
                out[i]=out.get(i,0)+x*m
    return Poly({i:x>>BITS for i,x in out.items() if x>>BITS},ceilshift(e)+len(out))

def crossmean(p,q):
    # Integral of p*q. Apply three small moment matrices to the larger tensor,
    # maintaining a common denominator, then one dot product.
    if len(p.c)>len(q.c): p,q=q,p
    err=ceilshift(p.err*(q.norm+q.err)+p.norm*q.err)
    if not p.c or not q.c: return I(-err,err)
    a=q.c
    den=S
    for shift,offset in zip((STRIDE**2,STRIDE,1),(3,2,1)):
        wanted={i//shift%STRIDE for i in p.c}
        limit=max(wanted)+max(i//shift%STRIDE for i in a)+offset
        D=math.lcm(*range(1,limit+1))
        den*=D
        weights=[[D//(i+j+offset) for j in range(limit-offset+1-i)] for i in range(max(wanted)+1)]
        b={}
        for key,x in a.items():
            j=key//shift%STRIDE
            base=key-j*shift
            for i in wanted:
                z=base+i*shift
                b[z]=b.get(z,0)+x*weights[i][j]
        a=b
    x=sum(c*a.get(i,0) for i,c in p.c.items())*6
    return I(x//den-err,-(-x//den)+err)

def bands(d,w):
    shape,c=d.wedges[w]
    xyz=[Poly({e:S}) for e in (STRIDE**2,STRIDE,1)]
    def cheb(x,n):
        a=[constant(1),x*2-1]
        while len(a)<n: a.append(a[1]*a[-1]*2-a[-2])
        return a[:n]
    terms=[a*b*c for a,b,c in product(*(cheb(x,n) for x,n in zip(xyz,shape)))]
    r=d.r
    check(len(c)==len(terms)*4*r)
    C=[[lincomb(terms,c[(b*r+j)::(4*r)]) for j in range(r)] for b in range(4)]
    p,v,t=xyz
    k=[p*((1-v)*a+v*((1-t)*b+t*c)) for a,b,c in zip(*VERT[w])]
    return C,k,xyz

def powers(k):
    out={O:constant(1)}
    for a in triples(2*DEG):
        if a==O: continue
        i=next(j for j,x in enumerate(a) if x)
        b=list(a)
        b[i]-=1
        out[a]=out[tuple(b)]*(k[i]-CENTER[i])
    return out

def dot(a,b): return sum(x*y for x,y in zip(a,b,strict=True))

def symmetric(size,func):
    a=[[None]*size for i in range(size)]
    for i in range(size):
        for j in range(i+1): a[i][j]=a[j][i]=func(i,j)
    return a

def wedge(m,t,basis,proj,w,nu):
    # band-major. A contains (kinetic + v) U in the fixed basis.
    C,k,xyz=bands(m.data,w)
    r=m.data.r
    kin=[dot(k,k)*m.u2,constant(m.u2)]+[x*(2*m.u2) for x in k]
    A=[[f*c for f in kin for c in row]+row for row in C]
    def contract_fixed(row): return [lincomb(row,g) for g in basis.gram[:r]]
    S0=[ [lincomb(row,g[:r]) for g in basis.gram[:r]] for row in C]
    HA=list(map(contract_fixed,A))
    F=symmetric(4,lambda i,j:dot(C[i],S0[j])-int(i==j))
    powers_k=powers(k)
    pt=[powers_k[i] for i in t.idx]
    P=[[lincomb(pt,coefs) for coefs in column[:r]] for column in proj]
    Z=[[dot(row,p) for p in P] for row in C] # Pt* U
    Y=[[lincomb(z,h) for h in m.h] for z in Z]
    M=symmetric(4,lambda i,j:dot(C[i],HA[j])+dot(Z[i],Y[j])-(F[i][j]+int(i==j))*nu)
    return SimpleNamespace(**locals())

def residual(z,pg):
    # X = trilinear interpolant of U*Ht U at cube corners. Use the same
    # polynomial everywhere. Approximation of X needs no accuracy hypothesis.
    r=z.r
    weights={b:math.prod(x if i else 1-x for x,i in zip(z.xyz,b)) for b in product(range(2),repeat=3)}
    def interp(i,j):
        a=z.M[i][j]+(z.F[i][j]+int(i==j))*z.nu
        return lincomb(weights.values(),[a.corner(b) for b in weights])
    X=symmetric(4,interp)
    A=[[(x-dot(X[b],[c[j] for c in z.C]) if j<r else x) for j,x in enumerate(row)]
       for b,row in enumerate(z.A)]
    # A now represents (kinetic+v)U-UX. Square A + Pt Y using all Gram blocks.
    T=iv(0)
    for b,row in enumerate(A):
        T+=sum(crossmean(x,lincomb(row,g)) for x,g in zip(row,z.basis.gram))
        for y,col in zip(z.Y[b],z.proj):
            py=sum(p*lincomb(row,c) for p,c in zip(z.pt,zip(*col)))
            T+=2*crossmean(y,py)
    GP={}
    for (i,j),gram in pg.items():
        g=lincomb([z.powers_k[a] for a in gram],gram.values())
        GP[i,j]=g
        yy=sum(row[i]*row[j] for row in z.Y)
        T+=(1 if i==j else 2)*crossmean(g,yy)
    check(T.h>=0,'negative squared residual')
    return SimpleNamespace(T=T,A=A,X=X,GP=GP)

# Bernstein tensor convex hull, without any sampling assumption.
def bernstein(p,n):
    # t^j has coefficient C(i,j)/C(n,j) at index i. These are in [0,1],
    # so the global l1 coefficient error need be added only once.
    D=math.lcm(*(comb(n,i) for i in range(n+1)))
    a=p.c
    check(all(max(unpack(i))<=n for i in a),'Bernstein degree')
    weights=[[comb(i,j)*(D//comb(n,j)) for i in range(j,n+1)] for j in range(n+1)]
    for shift in (1,STRIDE,STRIDE**2):
        b={}
        for idx,c in a.items():
            j=idx//shift%STRIDE
            for w in weights[j]:
                b[idx]=b.get(idx,0)+c*w
                idx+=shift
        a=b
    return [a.get(pack(*i),0)//D**3 for i in product(range(n+1),repeat=3)]

def controls(mat,n):
    coeffs=symmetric(4,lambda i,j:bernstein(mat[i][j],n))
    loss=max(sum(p.err+1 for p in row) for row in mat)
    bound=0
    tables=[]
    for j in range((n+1)**3):
        A=[[vec[j] for vec in row] for row in coeffs]
        bound=max(bound,max(sum(map(abs,row)) for row in A))
        tables.append(A)
    return bound+loss,loss,tables

def pd(A,t):
    # fraction-free Schur elimination on -A-t I. Strictly positive
    # leading minors suffice. No divisions required.
    a=[[-x-(t if i==j else 0) for j,x in enumerate(row)] for i,row in enumerate(A)]
    for j in range(4):
        b=a[j][j]
        if b<=0: return False
        for i in range(j+1,4):
            for k in range(j+1,4): a[i][k]=b*a[i][k]-a[i][j]*a[j][k]
    return True

def uniform(z):
    n=max(z.m.data.wedges[z.w][0])-1
    eps=Q(controls(z.F,max(8,2*n))[0],S)
    check(eps<1,'H2 failed')
    for deg in (2*n+2*DEG,2*n+2*DEG+8,2*n+2*DEG+20):
        bar,loss,table=controls(z.M,deg)
        # Monotone scan, prune using current certified dyadic lower bound.
        mu=bar
        for A in table:
            if pd(A,loss+mu): continue
            lo,hi=0,mu
            if not pd(A,loss):
                mu=0
                break
            while hi-lo>max(1,S>>22):
                mid=(lo+hi)//2
                if pd(A,loss+mid): lo=mid
                else: hi=mid
            mu=lo
            if not mu: break
        if mu>0: return eps,Q(mu,S),Q(bar,S),deg
    raise ValueError('H3 failed on wedge '+str(z.w))

def means(z):
    q=sum(crossmean(x,x) for row in z.F for x in row)
    tr=sum(z.M[i][i].mean()-sum(crossmean(z.F[i][j],z.M[j][i]) for j in range(4))
           for i in range(4))
    # wedge density matrix in B coordinates, both spins
    D=[[c-sum(z.F[b][j]*z.C[j][i] for j in range(4)) for i,c in enumerate(row)]
       for b,row in enumerate(z.C)]
    dens=symmetric(z.r,lambda i,j:2*sum(crossmean(D[b][i],z.C[b][j]) for b in range(4)))
    return q,tr,dens

def density(m,loc,mat):
    d=m.data
    B=[[scaled(x,34) for x in row] for row in d.B]
    A=[[dot(row,v) for v in mat] for row in B]
    # Signed orbit averages implement all 48 images, including stabilizers.
    sums=collections.defaultdict(lambda:iv(0))
    for g,row in zip(d.G,A):
        for h,col in zip(d.G,B):
            if g==h: continue
            u=tuple(x-y for x,y in zip(g,h))
            if not extinct(u,d.dia):
                sums[star(u)]+=dot(row,col)*sign(u,d.dia)
    count=collections.Counter(star(g) for g in waves(max(d.nq,4*d.nk)) if g!=O)
    check(set(sums)<=set(count) and set(d.s)<=set(count))
    a2=iv(0)
    ck2=iv(0)
    radius=0
    for key,n in count.items():
        N=sq(key)
        h=hartree(m,N)
        if N<=4*d.nk: ck2+=h*n
        sigma=sums[key]/n
        radius=max(radius,sigma.h-sigma.l)
        a2+=h*n*(sigma-d.s.get(key,0))**2
    return root(I(max(0,a2.l),a2.h)),root(ck2),Q(radius,S)

# Tests below are diagnostics only. No empirical tolerance is used in a proof.
def overlap(x,y):
    return x.l<=y.h and y.l<=x.h

def high_test(m,loc,e,t):
    # Independent 400-bit evaluation. Machin variant, direct series and
    # 1-D directional Taylor instead of tensor Taylor. Also repeat tail/error code.
    old=BITS
    gs=[(1,-1,3),(2,0,-2),(2,2,2),(-3,-3,1)]
    k=(Q(5,9),Q(2,7),Q(1,11))
    def snapshot(m,l,e):
        a=[m.p,m.u,m.u2,m.f0,m.f1,l.tail,l.far,l.sn,e.A,e.Pstar,e.Bt,iv(e.e),
           iv(l.tau),e.dl,e.rawtail,e.sig]+e.images
        for g in gs:
            key=star(g)
            a.extend([l.V[key],l.H[sq(g)],l.w0[key]])
        return [(x.lo(),x.up()) for x in a]
    def sample(m,t):
        a=[]
        for g in gs: a+=direct(m,g,k)+t.point(g,k)
        return [(x.lo(),x.up()) for x in a]
    base=snapshot(m,loc,e)+sample(m,t)
    def atan(q):
        return sum(iv((-1)**i)/((2*i+1)*q**(2*i+1)) for i in range(BITS)).widen(1)
    def ex(x): # |x| < 8 here, tail < 2*8^401/401!
        x=iv(x)
        check(x.mag()<=8*S and 2*8**401*S<factorial(401))
        a=v=iv(1)
        for j in range(1,401):
            v=v*x/j
            a+=v
        return a.widen(1)
    def cs(a):
        x=p*(a%8)/4
        check(x.mag()<=8*S)
        v=s=iv(1)
        for j in range(1,201):
            v=-v*x*x/((2*j-1)*2*j)
            s+=v
        return s.widen(1)
    def alternative(g,directional):
        q=[a+b for a,b in zip(g,CENTER if directional else k)]
        delta=[x-y for x,y in zip(k,CENTER)] if directional else O
        def series(r):
            x,y,z=[r**2*u*u*w for w in (sq(q),2*dot(q,delta),sq(delta))]
            # product exp(-y t/2) exp(-z t^2/2)
            a=[ex(-x/2)*sum((-y/2)**(j-2*i)*(-z/2)**i/(factorial(j-2*i)*factorial(i))
                           for i in range(j//2+1)) for j in range(DEG+1)]
            return sum(a),sum(a[:-1]),sum(a[:-2]),x,y,z
        r=m.r0
        a,b,c,x,y,z=series(r)
        f=2*root(2*r**3)*root(p*root(p))/root(m.om)
        if m.dia: return [f*a*root(2)*cs(sum(g)-i) for i in (0,2)]
        d,h,*_=series(m.r1)
        fp=4*root(p*root(p)*m.r1**5/m.om)*u
        return [f*a,2*f*((3-x)*a-y*b-z*c)/root(15)]+[fp*(d*i+h*j) for i,j in zip(q,delta)]
    try:
        precision(400)
        M=model(m.data)
        E=errors(M)
        L0=local(M)
        check(L0.v==loc.v,'v repeat')
        ref=snapshot(M,L0,E)
        p=4*(atan(2)+atan(3))
        u=2*p/m.a
        check(overlap(p,M.p))
        for g in gs:
            N=sq(g)
            y=u*u*N
            x=y*m.r*m.r
            V=2*ex(-x/2)/m.om*((m.C+3*m.D-x*m.D)*m.r**3*root((2*p)**3)-4*p*m.Z/y)
            if m.dia: V=V*2*cs(sum(g))
            h=8*p/y/m.om
            w=V+h*m.data.s[star(g)]*sign(g,m.dia)
            sg=sign(g,m.dia)
            for v,lo in [(V,loc.V[star(g)]*sg),(h,loc.H[N]),(w,loc.w0[star(g)]*sg)]:
                check(Q(lo.l,1<<old)<=v.lo()<=v.up()<=Q(lo.h,1<<old) or (lo.l==lo.h==0 and v.l<=0<=v.h),'independent local')
            for v in alternative(g,False)+alternative(g,True):
                ref.append((v.lo(),v.up()))
        for i,((l,h),(a,b)) in enumerate(zip(base,ref,strict=True)):
            # e and tau are upper endpoints of separate calculations
            if i in (11,12): check(b<=h and h-b<Q(1,2**100),'repeat upper')
            else: check(l<=a<=b<=h or (l==h and a<=l<=b),'precision '+str(i))
    finally: precision(old)
    print('PASS 400-bit repeat and independent potential, phases, projector and Taylor values',flush=True)

def quadrature_test(z,q):
    # Independently integrate F^2 by a rational interpolation rule in p.
    # With equal subdivisions use N+1 nodes for degree N, Jacobian in weights.
    a=sum(f*f for row in z.F for f in row)
    N=4*(z.m.data.wedges[z.w][0][0]-1)
    coeff=[0]*(N+1)
    for key,x in a.c.items():
        i,j,k=unpack(key)
        coeff[i]+=Q(2*x,S*(j+2)*(k+1))
    def rule(n):
        nodes=[Q(i,n-1) for i in range(n)]
        result=loss=0
        for x in nodes:
            poly=[1]
            for y in nodes:
                if y!=x:
                    poly=[(s-t*y)/(x-y) for s,t in zip([0]+poly,poly+[0])]
            weight=sum(3*c/(i+3) for i,c in enumerate(poly))
            result+=weight*sum(c*x**i for i,c in enumerate(coeff))
            loss+=abs(weight)*Q(a.err,S)
        return iv(result).widen(iv(loss).h)
    full=rule(N+1)
    short=rule(N)
    check(overlap(full,q) and not overlap(short,q),'quadrature sensitivity')
    print('PASS q nodes',N+1,full,'versus',N,short,flush=True)

def corrupt_test(raw,m,t,basis,proj,nu):
    # Rewrite one IEEE word and serialize the archive again, including CRCs.
    def rewrite(key,modify):
        b=io.BytesIO()
        with zipfile.ZipFile(io.BytesIO(lzma.decompress(raw))) as z,zipfile.ZipFile(b,'w') as out:
            for k in z.namelist():
                a=z.read(k)
                if k==key:
                    n=10+struct.unpack_from('<H',a,8)[0]
                    a=a[:n]+modify(a[n:])
                out.writestr(k,a)
        return lzma.compress(b.getvalue(),preset=1)
    for name,v in [('c0.npy',0x7ff0000000000000),('nk.npy',0),('shift.npy',35)]:
        try: read(rewrite(name,lambda p:v.to_bytes(8,'little')+p[8:]))
        except ValueError: pass
        else: check(False,'malformed file accepted')
    bad=read(rewrite('c0.npy',lambda p:struct.pack('<d',32.0)+p[8:]))
    check(sum(a!=b for a,b in zip(bad.wedges[0][1],m.data.wedges[0][1]))==1)
    z=wedge(model(bad),t,basis,proj,0,nu)
    try: uniform(z)
    except ValueError as err:
        check(str(err)=='H2 failed')
        print('PASS malformed cases refused, single changed c0 yields UNKNOWN (H2)',flush=True)
    else: check(False,'corruption passed')

def cubesum(m,e,k,visit):
    # Exact-projector direct evaluation with separable exponentials. No Taylor.
    N=e.cut
    total=[iv(0)]*len(m.h)
    for parity in range(2):
        def axisvals(i):
            for g in range(-N,N+1):
                if g%2!=parity: continue
                q=g+k[i]
                y=m.u2*(q*q)
                yield g,iv(q),y,exp(-m.r0**2*y/2),exp(-m.r1**2*y/2)
        c2=2/root(15)
        c=root(2)
        for a,b,d in product(*(axisvals(i) for i in range(3))):
            g=a[0],b[0],d[0]
            f=m.f0*a[3]*b[3]*d[3]
            if m.dia:
                row=[c*f*m.cos[(sum(g)-i)%8] for i in (0,2)]
            else:
                fp=m.f1*a[4]*b[4]*d[4]
                row=[f,c2*f*(3-m.r0**2*(a[2]+b[2]+d[2])),fp*a[1],fp*b[1],fp*d[1]]
            for j,x in enumerate(row): total[j]+=x*x
            visit(g,row)
    if m.dia: total=[sum(total)/2]*2  # original atom columns
    for x,img in zip(total,e.images):
        check(x.l>=S-img.h-e.rawtail.h and x.h<=S+img.h,'projector norm/image')
    return total

def point_test(z,res,e,pt):
    m=z.m
    d=m.data
    p,v,w=pt
    k=tuple(p*((1-v)*a+v*((1-w)*b+w*c)) for a,b,c in zip(*VERT[z.w]))
    # Evaluate by recurrence on the original Chebyshev coefficients.
    shape,coeff=d.wedges[z.w]
    def cheb(x,n):
        a=[1,2*x-1]
        while len(a)<n: a.append(2*a[1]*a[-1]-a[-2])
        return a[:n]
    mon=[a*b*c for a,b,c in product(*(cheb(x,n) for x,n in zip(pt,shape)))]
    C=[[iv(dot(mon,coeff[i::4*d.r])) for i in range(b*d.r,(b+1)*d.r)] for b in range(4)]
    U={g:[dot(c,[scaled(x,34) for x in row]) for c in C] for g,row in zip(d.G,d.B)}
    gram=symmetric(4,lambda i,j:sum(row[i]*row[j] for row in U.values()))
    sch=sum(gram[i][i] for i in range(4))
    Y=[[sum(direct(m,g,k)[i]*row[j] for g,row in U.items()) for i in range(len(m.h))] for j in range(4)]
    Y=[[dot(row,h) for h in m.h] for row in Y]
    X=[[x.at(pt) for x in row] for row in res.X]
    # Exact-projector residual, by summing row squares; check vB coverage first.
    check(all(max(map(abs,g))<=e.cut for g in set(z.basis.long)|set(U)))
    M=[[iv(0)]*4 for i in range(4)]
    r2=iv(0)
    def visit(g,P):
        nonlocal r2
        H=[dot(P,y) for y in Y]
        if g in z.basis.long:
            row=[scaled(x,90) for x in z.basis.long[g]]
            H=[h+dot(c,row) for h,c in zip(H,C)]
        if g in U:
            T=m.u2*sq([a+b for a,b in zip(g,k)])
            row=U[g]
            H=[h+T*x for h,x in zip(H,row)]
            for i in range(4):
                for j in range(4):
                    M[i][j]+=row[i]*(H[j]-z.nu*row[j])
            H=[h-dot(row,x) for h,x in zip(H,X)]
        r2+=dot(H,H)
    norms=cubesum(m,e,k,visit)
    exact=root(r2)
    exact.h+=root(e.rawtail*sum(dot(row,row) for row in Y)).h
    for i in range(4):
        for j in range(4):
            check(overlap(gram[i][j]-int(i==j),z.F[i][j].at(pt)),'F point')
            check((M[i][j]-z.M[i][j].at(pt)).mag()<=
                  (e.e*root(gram[i][i]*gram[j][j])).h,'M point')
    Z=[[a.at(pt) for a in row] for row in z.Y]
    A=[[a.at(pt) for a in row] for row in res.A]
    G=symmetric(len(m.h),lambda i,j:res.GP[i,j].at(pt))
    P=[[dot([v.at(pt) for v in z.pt],c) for c in col] for col in z.proj]
    val=iv(0)
    for a,y in zip(A,Z):
        val+=dot(a,[dot(a,g) for g in z.basis.gram])+dot(y,[dot(y,g) for g in G])+2*dot(y,[dot(a,col) for col in P])
    approx=root(val)
    check((approx-exact).mag()<=(e.e*root(sch)).h,'residual point')
    print('PASS Gram images and direct F,M,residual at',k,'norm exact',exact,'Taylor',approx,flush=True)

def tests(raw,m,l,e,t,basis,proj,pg,nu):
    high_test(m,l,e,t)
    z=wedge(m,t,basis,proj,0,nu)
    r=residual(z,pg)
    point_test(z,r,e,(Q(3,4),Q(2,3),Q(1,3)))
    point_test(z,r,e,(Q(4,5),Q(3,5),Q(2,5)))
    q,_,_=means(z)
    quadrature_test(z,q)
    corrupt_test(raw,m,t,basis,proj,nu)

def up(x,d=15): return Q(fmt(x,True,d))
def down(x,d=15): return Q(fmt(x,False,d))

def energy(m,l,e,t,basis,proj,pg,bp,nu):
    d=m.data
    eps=bar=Q(0)
    mu=None
    q=tr=R=iv(0)
    D=[[iv(0)]*d.r for i in range(d.r)]
    for w,weight in enumerate(SHARES):
        z=wedge(m,t,basis,proj,w,nu)
        f,h,b,degree=uniform(z)
        eps=max(eps,f)
        mu=h if mu is None else min(mu,h)
        bar=max(bar,b)
        qw,tw,dw=means(z)
        rw=residual(z,pg).T
        q+=weight*qw
        tr+=weight*tw
        R+=weight*rw
        for i in range(d.r):
            for j in range(d.r): D[i][j]+=weight*dw[i][j]
        print('wedge',w,'share',weight,'M Bernstein degree',degree,
              'eps <=',fmt(f),'mu >=',fmt(h,False),'mbar <=',fmt(b))
        print('  q',qw,'tr',tw,'R',rw,flush=True)
    a,ck,dr=density(m,l,D)
    B=8*nu+2*tr-l.sn/2
    def width(a): return a.up()-a.lo()
    print('Zone means by exact moments, integration truncation = 0. Total interval widths (rounding included)')
    for name,x in [('q',q),('Tr[(1-F)M]',tr),('R',R)]:
        print(name,x,'width <=',fmt(width(x),True,48))
    print('max density matrix mean width <=',fmt(max(width(x) for row in D for x in row),True,48))
    print('max sigma_G width <=',fmt(dr,True,48))
    print('s norm squared',l.sn,'a norm',a,'c_K',ck)
    print('B0',B,'width <=',fmt(width(B),True,48))
    eps,mu,bar=up(eps),down(mu),up(bar)
    q,R,a,ck=map(lambda x:up(x.up()),(q,R,a,ck))
    tau,err=up(l.tau),up(e.e)
    beta=bp-err-nu
    check(0<=eps<1 and mu>0 and bar>=mu and beta>0 and q>=0 and R>=0,'4.15 hypotheses')
    check(mu/(1+eps)>err,'nu not certified above exact fourth band')
    delta=beta+mu/(1+eps)
    print('eps <=',fmt(eps),'mu >=',fmt(mu),'mbar <=',fmt(bar),'beta >=',beta,'delta >=',delta)
    print('q <=',fmt(q),'R <=',fmt(R),'a <=',fmt(a),'c_K <=',fmt(ck))
    print('tau <=',fmt(tau),'e <=',fmt(err),'nu =',nu)
    common=2*bar*q/(1-eps)
    low=2*R/(delta*(1-eps))
    high=(a+2*ck*q)**2/2
    terms=[('local 8 tau',8*tau,8*tau),('nonlocal 8 e',8*err,8*err),
           ('orthogonality',common,common),('residual',low,0),('density',0,high)]
    for name,x,y in terms:
        print(name,'subtract <=',fmt(x),'add <=',fmt(y))
    print('largest contribution to width',max(terms,key=lambda a:a[1]+a[2])[0])
    lower=down(B.lo()-sum(x for _,x,_ in terms))
    upper=up(B.up()+sum(y for _,_,y in terms))
    check(lower<=upper)
    return lower,upper

def run():
    p=argparse.ArgumentParser(description='Conditional ENERGY bounds in Ry')
    p.add_argument('file')
    p.add_argument('beta',type=Q)
    p.add_argument('--nu',type=Q)
    p.add_argument('--threads',type=int,choices=(1,2),default=1,help='upper bound, serial implementation')
    p.add_argument('--tests-only',action='store_true',help='run sensitivity tests on the supplied small proposals')
    a=p.parse_args()
    if os.nice(0)<10: os.nice(10-os.nice(0))
    soft,hard=resource.getrlimit(resource.RLIMIT_AS)
    cap=5500<<20
    resource.setrlimit(resource.RLIMIT_AS,(cap if soft<0 else min(soft,cap),hard))
    with open(a.file,'rb') as f:
        raw=f.read((128<<20)+1)
    check(len(raw)<=128<<20,'xz size limit')
    sha=hashlib.sha256(raw).hexdigest()
    bp=a.beta
    nu=bp-Q(1,100) if a.nu is None else a.nu
    print('sha256',sha,"beta' =",bp,'nu =',nu,'threads used = 1',flush=True)
    d=read(raw)
    print('crystal',d.label,'nk',d.nk,'nq',d.nq,'columns',d.r,'waves',len(d.G))
    geometry()
    m=model(d)
    l=local(m)
    e=errors(m)
    print('Input decimals, binary64 data, shifts, s, v and fractions decoded exactly.')
    print('Scalar endpoints and polynomial coefficients in units of 2^-'+str(BITS)+
          ', errors propagated outward, no fixed rounding of Pt.')
    print('max |v-w0| inside <=',fmt(Q(l.rounding,S),True,30),'sum <=',fmt(Q(l.tau0,S),True,30))
    print('local tail <=',fmt(l.tail.up(),True,25),'including D3 remainder <=',fmt((1+d.dia)*l.far.up(),True,30))
    print('Taylor degree',DEG,'cube max |m_i|',e.cut,'K_p (inscribed)',e.Kp,'rho^2',e.rho2)
    print('P*',e.Pstar,'A <=',fmt(e.A.up(),True,32),'Bt <=',fmt(e.Bt.up(),True,32),
          'dl <=',fmt(e.dl.up(),True,32),'e <=',fmt(e.e,True,25),flush=True)
    check(bp>nu+e.e,'beta not positive')
    t=Taylor(m,e.cut)
    basis=fixed_basis(m,l)
    proj=projection(t,basis)
    pg=polygram(t)
    if a.tests_only:
        tests(raw,m,l,e,t,basis,proj,pg,nu)
        return
    lower,upper=energy(m,l,e,t,basis,proj,pg,bp,nu)
    print('AUDIT OF SPEC'+__doc__.partition('AUDIT OF SPEC')[2])
    print("Assuming GAP for sha256",sha,"and beta' =",bp,
          "i.e. lambda_5(H_w(k)) >=",bp,"for every k in B and every w in (W) of SPEC 2.1.")
    print('lower =',lower,'=',fmt(lower,False),'Ry')
    print('upper =',upper,'=',fmt(upper),'Ry')
    print('PROVED IF GAP')

if __name__=='__main__':
    try: run()
    except Exception as exc:
        print('UNKNOWN',type(exc).__name__,str(exc))
        sys.exit(1)
    finally:
        print('CPU %.3f s, peak RSS %d KiB'%(time.process_time(),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
