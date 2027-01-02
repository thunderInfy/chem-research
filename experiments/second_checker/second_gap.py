#!/usr/bin/env python3
"""
Independent GAP checker.  python3 second_gap.py FILE BETA [--threads 2]
RUN RECORD
Seven specified inputs. Times in CPU seconds (main process + compiler
children), memory in KiB (process peak RSS / max child peak RSS).
All ran at niceness 10 with --threads 2. Lc entries are upper bounds.

argon-a.xz 3/5 PROVED, CPU 12.708+0.148, RSS 634184/326964
a9e08ac5289eaf2450592aa3e70c130c2a0410bec509447e5aa61caeb7461f2b
C2=5623/500. Kuhn m=4, 192 cells. Lc=76493115569109/10000000000000000.
Minimum certified slack 1/20 Ry.
Ry slack and cell count [('1/20', 192)]

argon-b.xz 1 UNKNOWN, CPU 1.911+0.000, RSS 69284/0
8518a4982c7f840d2fa468af06463899c05365a7bbb1e2f16c86d36933cb0bd6
C2=5623/500. Strict five-column obstruction at X for v.
No mesh, Lc or certified slack.

diamond-a.xz 21/10 PROVED, CPU 6.890+0.146, RSS 669712/99868
cb9d7773ede6c751d4dd397d6e40d3416745226a611cb867cbb944e25d2d05e2
C2=1207/250. Kuhn m=4, 192 cells. Lc=84859817777511/5000000000000000.
Minimum certified slack 1/50 Ry.
Ry slack and cell count [('1/50', 3), ('1/25', 3), ('1/20', 186)]

diamond-b.xz 49/20 UNKNOWN, CPU 2.110+0.000, RSS 69120/0
042db2f2c9a67ee52fe2513d362acf1658d85ffacebfe8fd794b7f89a294d7f3
C2=1207/250. Strict five-column obstruction at X for v.
No mesh, Lc or certified slack.

ar-21-130-1286.xz 128469/200000 PROVED, CPU 17.352+0.144, RSS 745664/440052
c74d8c36f756eadfe622d8869307542b61831c9b42035edfbf8e38f5cb3d3d71
C2=5623/500. Kuhn m=4, 192 cells. Lc=76493115569109/10000000000000000.
Minimum certified slack 1/20 Ry.
Ry slack and cell count [('1/20', 192)]

trial-23.xz 22037/10000 PROVED, CPU 9.566+0.138, RSS 775152/145644
ed2b0ab71cb0aa73d1fd713cfe978f83e01fc5030a8b2a33fca08d632d4f2ca4
C2=1207/250. Kuhn m=4, 192 cells. Lc=84859817777511/5000000000000000.
Minimum certified slack 1/1000 Ry.
Ry slack and cell count [('1/1000', 2), ('1/100', 2), ('1/50', 6), ('1/25', 4), ('1/20', 178)]

ar-19-80-864.xz 128469/200000 PROVED, CPU 14.910+0.148, RSS 714284/382296
f940627a57450dce0c7d0d65557b9acdc06c03194c64c19e1b95d8a421940c3d
C2=5623/500. Kuhn m=4, 192 cells. Lc=76493115569109/10000000000000000.
Minimum certified slack 1/20 Ry.
Ry slack and cell count [('1/20', 192)]

No supplied input unrun. Regression tests include deliberately excessive
beta'=3 on argon-a and replacing just its first density integer by
-40 * 2^56 at beta'=3/5. Both printed negative control UNKNOWN after
the strict X test. The modified archive (rebuilt in memory) had SHA256
b0fbd9791203208c2c8559cdf5931603ba062bd71a9f3ffe0b6a3704a4813316.

The record above is for the final rerun. An earlier pass with a uniform
1/10^7 reserve gave the same verdicts. No positive verdict depends on
the regression tests. They compare coefficients and tails against
105-digit Decimal arithmetic, compare the polynomial with direct P,
check a direct integer convolution and the weighted exterior Gram,
test all 48 transformations on sample stars, reject truncation and a
range violation, and run the two negative controls. During development
the test harness needed fixes to a parity exponent and initialization
of k2. The final selftest printed 'selftest passed'.
END RECORD
The following is my proof and audit. The part starting at CHECKLIST also
prints on a normal invocation. 'python3 second_gap.py selftest 0' runs
the regression tests. No use of energy information or of nu.

Scope and SPEC issues
---------------------
* In 2.1 nearest must preserve inversion (for example round equal inputs
  identically). Independent choices in an exact tie would need a proviso.
  Model certifies one nearest integer on the whole star, with the diamond
  signs applied afterwards. A possible tie doesn't affect my GAP estimate.
* 3 does not specify bounds for nk,nq,r, whether the three degree triples
  must coincide, the storage length of the Unicode string, or all ZIP
  framing details. I check triples separately, nonnegative sizes, finite
  coefficients, standard stored NPZ without encryption, descriptors, archive
  comment or padding, U2/U7 strings. I can decline other encodings or sizes
  for resource reasons. I check both the local headers and decoded entries.
  No authentication is assumed. Files with bad data get no certificate.
* 4.7's suggestion to reduce GAP by symmetry needs a quantitative loss
  if using proximity to one symmetric potential. The class as a whole
  also maps to itself under the twisted symmetry, so a direct uniform
  sector proof would suffice. My intermediate potential need not be
  symmetric. I pay the full distance from every transformed w.
  In 4.7 I read |Bm-AX|^2/a0 as a scalar times identity.
* 4.13's proof cannot rotate the lattice at fixed k to make the
  differentiation direction vertical. Rotate the p basis and the
  continuum integrals and weighted estimates instead. This yields
  direction-independent bounds before sampling, as below.
* In 4.14 Pt needs the factor Omega^(-1/2) from P. The text naming
  the Taylor polynomial of p^ and phases does not say this explicitly.
  The literal unnormalised version cannot have the claimed vanishing
  error as the degree and cutoff tend to infinity. I include the factor.
  Extension to all k by relabelling also presupposes using the symmetry
  images on B and transporting the approximation (or its operator).
  A single fixed Taylor polynomial isn't periodic under that relabelling.
* I have not audited ENERGY (1.5, 2.3, 4.1--5, 4.15), the orbital
  interpolation / symmetrised density formulas beyond the GAP geometry
  and symmetry, Lemma 7's full numerical prescription, the full Gamma
  eigenvalue test in 4.13 or the unused bounds in 4.14 (2T, 2', rounded
  polynomials, row-Gram recipe). No claim about them is needed here.

Proof details
-------------
All Fourier matrices below act on the equal-parity lattice. In Model,
the factors in 1.4 reduce to sf, 2 sf/sqrt(15) and pf after dividing
by sqrt(Omega). These follow also by transforming the normalised scalar
Gaussian and applying -Laplacian or i times a partial derivative in q,
using radial second and fourth moments 3r^2/2,15r^4/4. For diamond the
two phases give the real sine and cosine pair by a constant unitary.
The real s off-diagonal in h keeps its given negative sign.

The star ordering uses twice the three g's for the secondary key.
For a sign set of even size the sum of m changes by -4e where
e=sum_D m_i/2. For odd size the new sum is minus (old sum - 4e).
This proves D1 including the sine sign. The character is multiplicative
on this lattice. A stabilizer with negative character needs cosine zero
and odd sign count, hence a zero component by invariance of the product.
Conversely flipping that zero suffices (D2). Consistency under composition
also follows from D1 using whichever of sine or cosine is nonzero,
since sign parities multiply. Thus Trial's extinction test and eps give
covariance, including inversion. This proves Lemma 3 for the center by
permuting the basis with those signs. For general w the same calculation
transports the coefficients with that character. The p columns transform
orthogonally with scalar p coupling. The two diamond columns have the
common character and an extra constant sign on the sine column.
The transported w therefore satisfies the very same W bounds.

D3 follows since fixing two coordinates gives at most two choices for
the third, the counting majorant grows by <=(N+1)/N, and the positive
bracket by at most the same factor. Model.tail sums actual multiplicities
and phases first. The local perturbation from the finite reference in
prepare has norm <= the l1 loss by the triangle inequality for unitary
shifts. Inside nq use 3/2 ulps per entry plus dropped v. Outside use D3.
Thus bounded perturbation of diagonal kinetic energy gives selfadjointness,
compact resolvent and the stated common form domain, since the Gaussian
columns (including derivatives of any fixed order) are square summable
locally uniformly in k. The same facts imply form continuity and permit
the differentiation in 4.6. All positivity arguments work over C.

The needed P1 and P1' estimates follow directly by Parseval of the
periodised modulated Gaussian-polynomials. On expanding the integral on
one cell the main term is the continuum inner product and the other
correlations are bounded by exp(-alpha |R|^2/2) times weighted norms
by Cauchy-Schwarz. Phases have modulus one. Absolute convergence holds.
In P1, 2|R|^2/a^2=j has at most (2 sqrt(2j)+1)^3 <=57j^2 choices. In
P1' the three odd components of 4D/a have prescribed sum mod 4, so
four sign choices per absolute triple. For squared sum 8i+3 the first
two positive odd magnitudes are 2b+1 with b <=sqrt(2i), fixing the last.
This gives four at zero and <=4(sqrt(2i)+1)^2 <=16i+8 at i>=1.
Summing geometrically gives the stated sigmas. For different atoms
bound both cross terms together by a sum of squares.

Apply these estimates to each whole combination after multiplying by
h^(1/2), in coordinates with the direction as polar axis. In moments,
l=0,2,1 denotes radial power of s1,s2,p respectively. Integration of
z^(2j) gives the rising factorial (l+3/2)_j r^(2j) times the angular
average 1/(2j+1) for s or at most 3/(2j+3) for p (attained along z).
Exponential weighting multiplies by (1-2 alpha r^2)^(-l-j-3/2).
Different angular blocks separate by parity and azimuth. Use the trace
of the positive s block after h weighting, retaining the main s1,s2
cross term from p_s2/p_s1=2 |x|^2/(sqrt(15) r0^2) and dropping its
nonpositive weighted correction. For diamond the atoms have the same
single-column bound. This proves moments(j) >= ||Z_j h^(1/2)||^2.
Product differentiation then gives curvature, the crude variant of
4.13. These calculations keep the lattice fixed.

For the vertex calculation only, replace the rows on supp R by the
Taylor polynomial (poly), leaving all other rows exact. In 4.14 the
scalar exponential remainder follows by integrating its next derivative
along a real segment. For any column combination apply P1/P1' to the
continuum remainder times that combination (still rapidly decreasing),
and enlarge the row sum to all rows. This gives polynomial_error by
moments(d+1), the radius u sqrt(5)/4 and the triangle inequality on
the two outer products. The radius follows from the orthogonal chains
of geometry. For the outer rows outside() bounds the squared Frobenius
norm without h. In terms of x=r0^2 q^2 the factor (x-3)^2 exp(-x)
decreases for x>=5. The p factor also decreases in the range checked.
Use |G+k|>=u(sqrt(N)-sqrt(5)/2). Beyond 1400 use the weaker linear
bound on its square, majorise the polynomial by positive monomials,
and use the D3 counting argument with ratio exponent three.

My replacement for Lemma 7
---------------------------
Use the positive diagonal D_m = 1+d|m|^2 (local notation in this proof)
and the column matrix R with exact binary64 entries of finite support.
At each vertex let A = kinetic + finite local reference + modified
projector term - alpha, alpha <= cap. The claim needed on the complement
R*D z=0 is z*Az >= a z*D z. In complement drop the positive projector
term. On each unordered local edge touching |m|^2>=N, pay |v_ij| on
each diagonal by 2xy<=x²+y². Thus outside pay at most vsum. The radial
lower bound u²(sqrt(N)-sqrt(5)/2)^2 - cap - a(1+dN) exceeds vsum and
is increasing by the derivative check. Inside pay vsum minus the
absolute internal row sum. Bound the kinetic energy by taking the
tangent of |k|² at uW/2, then the minimum of the resulting affine
function on the six vertices (kk/16). The code checks positivity
after adding 32 (D R0)(D R0)* on this finite block. R0 is embedded
literally among R's columns. Thus the added form vanishes on z.

S=R*D R has defect below 1e-8, so every form vector decomposes uniquely
as R x + z with R*D z=0, by solving S x=R*D f. Let J=R*A R. Completing
the square on D^(1/2) z orthogonal to D^(1/2) R gives the lower form on x
    J - (R*A D^(-1) A R - J* S^(-1) J)/a .
Indeed the subtracted numerator is the Gram of D^(-1/2) A R after
orthogonal projection off D^(1/2) R. Replace S^(-1) below by
I/(1+1e-8). To see exactly what Reduction.vertex computes, take Y as
the local and kinetic part of AR including -alpha R, on supp R.
Let P be the polynomial rows, Fh=h P*R. There AR=Y+P Fh and its
weighted Gram expands to C+U1+U1*+Fh*G Fh (G here without s.tail).
Off supp R it is vR+P_exact Fh. Use twice each separate weighted Gram,
bounding the latter projector Gram by outside divided by the minimum
exterior D. All contractions use precomputed pairwise Grams. Thus adding
a common 16 T T* (four columns) and checking positivity at each vertex
proves the needed inequality on T*x=0, codimension <=4 independent
of the vertex. Subtracting the polynomial and W losses gives the
exact vertex hypothesis with beta' increased by the printed slack.

For 4.6 subtract C2 |k|^2 ||f||^2/2 from the nonlocal expectation to
get a concave function on segments. Jensen then costs C2/2 times
the variance, kinetic costs the variance exactly. Min-max follows
by intersecting that common subspace with the first five eigenvectors.
The sector has volume 4/48 in u units (positive simplex cut at 1 on
three axes, then divide by six permutations). geometry verifies
containment, disjoint interiors by two planes, and equal total volume.
Closedness gives coverage even of faces. For split, the indicators of
ordered coordinates give the successive edges of an orthogonal chain.
Sorting fractional parts in each half-grid cube gives the six Kuhn
paths. Keeping all vertices ordered gives the ordered region, since
for equal integer parts the same sorting enforces the desired order.
Each retained path again has orthogonal steps, permuted and halved.
All four vertices lie on the sphere about the first-last midpoint
with squared radius Lc, bounding every barycentric variance from above.

Numerical certificate
---------------------
I uses inclusive integer endpoints in units 2^-160. Outward floor and
ceiling apply also to reciprocal. Square roots use integer square root.
Machin follows from tan(4 atan(1/5))=120/119, subtracting atan(1/239)
in the first quadrant. atan_inv bounds the alternating series by the
first omitted term. cs uses periodicity, sign and sqrt(2)/2. expneg
halves to [0,1/8], uses Taylor with remainder <=8^-33/33! <2^-160,
then squares. All comparison thresholds passed to the proof are exact
fractions or explicit outward bounds.

For the dense certificate use U=2^-52, twice binary64 unit roundoff.
All matrix product estimates used in decisions apply to every order
of ordinary summation, including binary trees, SIMD, FMA or any
combination. Each product's path through a dot of length n has at
most n+1 roundings. Expanding the sum along these paths bounds the
absolute error entrywise by gamma(n) times |A| |B| with entrywise
absolutes, since (1+U)^(n+1)-1 <= 2U(n+1) here. Taking Frobenius norms
gives gamma(n) ||A||_F ||B||_F by Cauchy-Schwarz. In sumprod use
256 + number of chunks for n. Extra contractions of a tensor simply
regroup entries and apply the same bound. combine uses the triangle
inequality with the magnitudes of coefficients multiplying the individual
Frobenius norms. In vertex, monomials have <=12 factors (dyadic
differences exact), included by adding 20 to the contraction length.
This covers their relative error also on the input radius term via
up's inflation. The last scalar shift is checked within 1e-14 and
each rounded pair product within 4e-13 (magnitudes <=10).

Ball stores separate bounds f on the norm of the computed center and
e on the error. Addition uses U times the sum of center norms, product
input errors use e1(f2+e2)+f1 e2. A converted scalar and product use
4U, diagonal row scaling 12U including reciprocal formation. D and
integer indices are exact. In fn the sum of nonnegative squares has
<5e8 terms, so relative error <3e-7. A proposed root is accepted
only by checking its square against (1+1e-6) times that sum plus
1e-270. This does not assume correct rounding of libm. Positive
scalar estimates rounded in forming a bound (including gamma and the
bounds summed in combine) use fewer than 10000 operations per
evaluation and up inflates by 1+1e-9. No cancellation is used in
these estimates. Absolute underflow errors <=1e-307 per operation
can be included even with flush to zero. On a dot they add along
<=2n nodes with relative amplification <2, not multiplied by operand
magnitudes. Even after aggregating over 5e8 entries the allowance
1e-260 per bound (or 1e-270 on the norm square) more than covers
these. Numeric inputs to scaling are small or explicitly range checked,
with the sole external beta converted for screen against identity.
An exception, nonfinite bound or failed verification gives no proof.
pd proposes L from the center minus pad I and checks the full
Frobenius residual against pad after adding input radius and diagonal
subtraction rounding. This proves strict positivity even for a poorly
computed factor. screen tests a five-column restriction of beta I-H_v
using kinetic rounded up, so a positive test itself excludes GAP by
min-max. Only the word UNKNOWN is used for this outcome.

In complement the off-diagonal conversion costs <=U times the row
absolute sum <=100. The sum itself has error <=gamma(3501)*100.
All other diagonal terms use at most 16 roundings on magnitudes with
sum below 5000 (kk and k2 width checked). Thus <3e-10 per row in
Euclidean norm, giving <1e-7 Frobenius. The k2 allowance in Reduction
uses the checked width <2^-100, |m|^2<=1024, |2m_i|<=64.
The one-dimensional factors in poly have interval width <2^-100,
so using a midpoint costs at most U times magnitude plus 2^-100.
The same holds for the few fixed prefactors. Each tensor entry uses
at most three terms with sum of absolute products below 45, counting
the prefactor: 0.2*6^3 for p, 3*0.2*3^3 for s2, <=sqrt(2)*0.2*3^3
for the others. At most 12 binary64 roundings on a product path
including conversions give error <2e-13 per entry. The integer
multiplier rounds sqrt(number of entries) up. Thus these enclosures
are independent of any fitted Taylor or FFT accuracy.

In cyclic, the primitive coordinates turn convolution into addition in
Z^3. |g_i|<=15 on the local reference and <=16 on R, so all outputs
are represented uniquely modulo 64, including the entire exterior.
SOURCE does bit reversal and the ordinary even/odd radix-2 DFT
recursion in each dimension, using a conjugated product and taking
the real part after forward transform divided by 64^3 for inversion.
roots halves pi/2 four times. Its checked widths give complex error
<4U on each unit twiddle. A complex product takes four real products
and two sums, so has norm error <=6U times the product of norms
by expansion and Cauchy-Schwarz. For a butterfly (x +/- w y), each
output thus has error <=16U (|x|+|y|). The pair error in 2-norm
is <=32U times the ideal output norm (the exact butterfly scales
by sqrt(2)). The same estimates propagate a componentwise absolute
majorant with multiplier 1+32U at each stage. Hence for the potential,
including conversion, max frequency error is <=((1+32U)^19-1) vsum.
For R apply the 2-norm result through 18 stages, then the pointwise
product using the max frequency estimate and |DFT(v)|<=vsum, then 18
inverse stages. The two exact sqrt(size) factors cancel the division.
Total Frobenius error <=((1+32U)^57-1) vsum ||R||_F is covered by
4096U vsum ||R||_F including rounding of this estimate. Even allowing
a factor 64^3 per transform on tiny absolute underflows is harmless
at 1e-260 (inputs have D-Gram checked and vsum<100). No use of
a numerical FFT library for decisions.

CHECKLIST
The independent GAP proof uses the following results and checks.
* Model, fields, Trial check 1.1--4, 2.1 and 3 including h positivity.
  eps, Trial, Model implement D1/D2 and Lemma 3 (4.10). geometry
  checks 4.9. Character and moment proofs are in the source header.
* Model.tail checks D3 (4.11), prepare pays the l1 perturbation for W.
* moments checks P1/P1' (4.12) on weighted Gaussian combinations.
  curvature uses 2 times (moment1 + sqrt(moment0 moment2)) for the
  second derivative by 4.13. poly, polynomial_error and outside
  check the normalised Taylor estimate of 4.14 and an exterior bound.
* complement verifies the infinite diagonal comparison. Reduction
  verifies the D Gram condition and computes a lower form by completing
  squares. cyclic bounds the full FFT convolution. pd checks positivity
  by an enclosed residual. screen can instead certify an obstruction.
* split, lc and mesh check 4.8 and Lemma 6' (4.6) including the common
  four constraints, every vertex and the interpolation margin.
Software assumptions include correct CPython integers, fractions and
conversions, standard hashlib/lzma/zipfile and array decoding, supplied
NumPy, IEEE binary64 basic arithmetic in nearest mode, ordinary dot
products (any summation order, no Strassen or reduced precision), and
g++ implementing SOURCE with standard two-double layout and strict FP.
Matrix proof products include the pathwise 2U(n+1) bound in the header.
LAPACK, QR and floating square roots only propose or are checked.
"""
import os, sys, io, zipfile, lzma, struct, ast, hashlib, math, itertools, argparse
import resource, time, tempfile, pathlib, functools, subprocess, ctypes
from fractions import Fraction as F

def require(test, why):
    if not test:
        raise ValueError(why)

def setup(threads):
    global np
    require(threads in (1,2),"threads")
    soft,hard=resource.getrlimit(resource.RLIMIT_AS)
    if soft==resource.RLIM_INFINITY or soft>5_000_000_000:
        resource.setrlimit(resource.RLIMIT_AS,(5_000_000_000,hard))
    if os.nice(0)<10:
        os.nice(10-os.nice(0))
    for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
        os.environ[var]=str(threads)
    folder=pathlib.Path(__file__).resolve().parent
    global temp
    temp=tempfile.TemporaryDirectory(dir=folder)
    with zipfile.ZipFile(folder/'numpy.zip') as z:
        z.extractall(temp.name)
    sys.path.insert(0,temp.name)
    import numpy as np
    require(sys.byteorder=='little' and np.dtype(float).itemsize==8,"machine")
    np.seterr(over='raise',invalid='raise',divide='raise',under='ignore')

def norm(m):
    return sum(t*t for t in m)

def waves(n):
    require(0<=n<=4096,'negative or unsupported cutoff')
    h=math.isqrt(n)
    def key(m):
        a,b,c=m
        return (norm(m),b+c,a+c,a+b)
    return sorted(((i,j,k) for i in range(-h,h+1)
                 for j in range(-h+(i+h)%2,h+1,2)
                 for k in range(-h+(i+h)%2,h+1,2)
                 if i*i+j*j+k*k<=n),key=key)

def rep(m):
    return tuple(sorted(map(abs,m),reverse=True))

def eps(m):
    odd=sum(x<0 for x in m)%2
    return (-1)**(sum(abs(x) for x in m if (x<0)!=odd)//2)

def decode(a):
    z=a.T.copy().view('<u8').ravel()
    return ((z>>1)^(-(z&1))).view('<i8')

def fields(raw):
    limit=256<<20
    dec=lzma.LZMADecompressor(format=lzma.FORMAT_XZ,memlimit=limit)
    b=dec.decompress(raw,max_length=limit)
    require(dec.eof and not dec.unused_data,"xz framing or resource limit")
    magic,d1,d2,n1,n2,size,off,comment=struct.unpack('<4s4H2IH',b[-22:])
    require(magic==b'PK\005\006' and d1==d2==comment==0 and n1==n2
            and n1 in (10,11) and size+off+22==len(b),"ZIP framing")
    result={}
    pos=0
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        require(len(z.infolist())==n1 and z.start_dir==off,"ZIP directory")
        cd=off
        for a in sorted(z.infolist(),key=lambda a:a.header_offset):
            require(a.header_offset==pos and a.compress_type==0 and not a.flag_bits
                and a.compress_size==a.file_size and a.orig_filename==a.filename
                and not a.volume,"ZIP member")
            sig,ver,flag,method,mt,md,crc,c,u,n,e=struct.unpack_from('<4s5H3I2H',b,pos)
            require(sig==b'PK\003\004' and flag==method==0 and crc==a.CRC,
                    'local header')
            require(n==len(a.filename) and b[pos+30:pos+30+n]==a.filename.encode('ascii'),
                    'local name')
            pos+=30+n
            if c==u==0xffffffff:
                require(e==20 and struct.unpack_from('<HHQQ',b,pos)==(1,16,a.file_size,a.file_size),
                        'ZIP64 size')
            else:
                require(c==u==a.file_size and e==0,'ZIP size or extras')
            pos+=e+a.file_size
            cd+=46+len(a.filename.encode('ascii'))+len(a.comment)+len(a.extra)
            name=a.filename[:-4]
            require(a.filename.endswith('.npy') and name not in result,'field name')
            f=z.read(a)
            require(f[:8]==b'\x93NUMPY\x01\x00','npy version')
            end=10+int.from_bytes(f[8:10],'little')
            require(end%16==0 and end<=len(f) and f[end-1]==10,'npy length')
            header=f[10:end-1].decode('ascii').strip(' ')
            require(all(ch.isprintable() for ch in header) and '#' not in header,'npy header')
            node=ast.parse(header,mode='eval').body
            d=ast.literal_eval(node)
            require(isinstance(node,ast.Dict) and len(node.keys)==3 and
                    set(d)=={'fortran_order','shape','descr'} and d['fortran_order'] is False,
                    'npy dictionary')
            ty=d['descr']
            shape=d['shape']
            require(ty in ('<i8','|u1','<f8','<U2','<U7') and type(shape)==tuple and
                    all(type(i)==int and 0<=i<=limit for i in shape) and
                    end+np.dtype(ty).itemsize*math.prod(shape)==len(f),'npy data')
            result[name]=np.frombuffer(f,dtype=ty,offset=end).reshape(shape)
        require(pos==off and cd==len(b)-22,'extra ZIP data')
    return result

class Trial:
    def __init__(self,raw):
        f=self.arrays=fields(raw)
        def get(key,typ,shape):
            a=f[key]
            require(a.dtype.str==typ and a.shape==shape,key+' type or shape')
            return a
        require(f['crystal'].shape==() and f['crystal'].dtype.str in ('<U2','<U7'),
                'crystal')
        self.crystal=str(f['crystal'].item())
        require(self.crystal in ('ar','diamond'),'crystal value')
        self.ar=self.crystal=='ar'
        require(f['crystal'].tobytes()==self.crystal.encode('utf-32le').ljust(f['crystal'].nbytes,b'\0'),
                'Unicode encoding')
        require(set(f)==set('nk nq columns crystal s shift u c0 c1 c2'.split()) |
                (set() if self.ar else {'stars'}),'fields')
        self.nk,self.nq,self.r=(int(get(key,'<i8',())) for key in ('nk','nq','columns'))
        r=self.r
        self.waves=waves(self.nk)
        self.mq=waves(self.nq)[1:]
        stars=list(dict.fromkeys(map(rep,self.mq)))
        S=len(stars)
        if not self.ar:
            stars.sort(key=lambda m:(norm(m),m))
            require(get('stars','<i8',(S,3)).tolist()==[list(m) for m in stars],'stars')
        self.s=dict(zip(stars,map(int,decode(get('s','|u1',(8,S))))))
        for m,x in self.s.items():
            require(abs(x)<1<<62,'density')
            if not self.ar and m[2]==0 and sum(m)%4==2:
                require(x==0,'forbidden star')
        shift=get('shift','<i8',(r,))
        require(np.all((0<=shift)&(shift<=34)),'shifts')
        nw=len(self.waves)
        U=decode(get('u','|u1',(8,r*nw))).reshape(r,nw)
        for row,sh in zip(U,shift):
            lim=1<<(35-int(sh))
            require(row.min()>=-lim and row.max()<=lim,'column range')
        self.U34=(U<<shift[:,None]).T
        for key in ['c0','c1','c2']:
            a=f[key]
            require(a.ndim==5 and all(1<=n<=64 for n in a.shape[:3]) and
                    a.shape[3:]==(4,r) and a.dtype.str=='<f8' and np.isfinite(a).all(),
                    key+' dimensions or values')

# Outward fixed point at 160 fractional bits. No libm.
D=1<<160
def ceil(x,y):
    return -((-x)//y)
class I:
    __slots__=('l','h')
    def __init__(self,x,h=None):
        if h is not None:
            self.l,self.h=x,h
        elif isinstance(x,I):
            self.l,self.h=x.l,x.h
        elif isinstance(x,int):
            self.l=self.h=x*D
        else:
            y=F(x)*D
            self.l,self.h=math.floor(y),math.ceil(y)
    def __add__(x,y):
        y=I(y)
        return I(x.l+y.l,x.h+y.h)
    __radd__=__add__
    def __neg__(x):
        return I(-x.h,-x.l)
    def __sub__(x,y):
        return x+-I(y)
    def __rsub__(x,y):
        return -x+y
    def __mul__(x,y):
        y=I(y)
        a=(x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h)
        return I(min(a)//D,ceil(max(a),D))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=I(y)
        require(y.l>0,'denominator')
        return x*I(D*D//y.h,ceil(D*D,y.l))
    def __rtruediv__(x,y):
        return I(y)/x
    def __pow__(x,n):
        require(type(n)==int and n>=0,'power')
        if n==0:return I(1)
        if n==1:return x
        a=x**(n//2)
        return a*a if n%2==0 else a*a*x
    def sqrt(x):
        a,b=math.isqrt(x.l*D),math.isqrt(x.h*D)
        return I(a,b+(b*b<x.h*D))
    def upper(x):return F(x.h,D)
    def lower(x):return F(x.l,D)
    def mid(x):return float(F(x.l+x.h,2*D))
    def mag(x):return F(max(-x.l,x.h),D)
    def expneg(x): # exp(-x), by Taylor on [0,1/8], remainder <= 1/8^33 / 33!
        require(x.l>=0,'exp sign')
        s=max(0,(8*x.h).bit_length()-160)
        z=x/(1<<s)
        p=I(1)
        for n in range(32,0,-1):
            p=1-z*p/n
        p=I(p.l-1,p.h+1)
        for i in range(s):p=p*p
        return p

def atan_inv(n):
    # alternating integral of geometric series, first omitted term bounds tail
    p=sum(F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(40))
    return I(math.floor(p*D), math.ceil((p+F(1,81*n**81))*D))
PI=16*atan_inv(5)-4*atan_inv(239) # Machin, tangent addition and first quadrant
SQ=I(2).sqrt()
def cs(sig):
    return [I(1),SQ/2,I(0),-SQ/2,I(-1),-SQ/2,I(0),SQ/2][sig%8]

class Model:
    def __init__(self,trial):
        self.trial=trial
        self.ar=trial.ar
        if self.ar:
            a,r,c,b,Z,r0,r1='10.04','0.4','-7.1','0',8,'0.31738081','0.35161921'
            h=[['10.24948699','-2.16984522'],['-2.16984522','5.60251627']]
            h=[row+[0]*3 for row in h]+[[0,0]+['4.97880101' if i==j else 0 for i in range(3)] for j in range(3)]
        else:
            a,r,c,b,Z,r0,r1=F('3.566810')/F('0.529177210903'),'0.34883045','-8.51377110','1.22843203',4,'0.30455321',0
            h=[['9.52284179',0],[0,'9.52284179']]
        self.h=[[2*F(x) for x in row] for row in h]
        for i,row in enumerate(self.h):
            require(row[i]>sum(map(abs,row))-row[i],'h positivity')
        self.a,self.r,self.c,self.b,self.Z,self.r0,self.r1=map(I,(a,r,c,b,Z,r0,r1))
        self.om=self.a**3/4
        self.u=2*PI/self.a
        self.k2=self.u**2
        self.g=(self.u*self.r)**2/2
        self.L=(2*PI)**3
        self.sf=(8*PI*PI.sqrt()*self.r0**3/self.om).sqrt()
        self.pf=(16*PI*PI.sqrt()*self.r1**5/self.om).sqrt()
        self.v={}
        for m in trial.s:
            x=self.w0(m)
            q=1<<56
            n=(x.l*q+D//2)//D
            require(x.h*q-D*n<=D//2,'nearest v unresolved')
            self.v[m]=n
    @functools.lru_cache(None)
    def radial(self,N):
        q=self.u**2*N
        return 2/self.om*(self.g*N).expneg()*(-4*PI*self.Z/q+
                self.L.sqrt()*self.r**3*(self.c+self.b*(3-q*self.r**2)))
    def V(self,m):
        return I(0) if not norm(m) else self.radial(norm(m))*(1 if self.ar else 2*cs(sum(m)))
    def hartree(self,m):
        return 8*PI/(self.om*self.u**2*norm(m))
    def w0(self,m):
        if not norm(m):return I(0)
        return self.V(m)+self.hartree(m)*F(self.trial.s.get(rep(m),0)*(1 if self.ar else eps(m)),1<<56)
    def v56(self,m):
        return self.v.get(rep(m),0)*(1 if self.ar else eps(m))
    def tail(self):
        # D3 with actual star multiplicities and phases for finite prefix
        require(self.Z.l>0 and self.b.l>=0 and (self.c+3*self.b).h<=0,'D3')
        n=self.trial.nq
        N=max(n,1400)
        rho=self.g.expneg()*F((N+1)**2,N*N)
        require(rho.h<D,'D3 ratio')
        tot=0
        if n<N:
            phases=[2*max(abs(cs(i).l),abs(cs(i).h)) for i in range(8)]
            for m in waves(N):
                if norm(m)>n:
                    tot+=max(0,-self.radial(norm(m)).l)*(D if self.ar else
                                phases[sum(m)%8])
        return F(tot,D*D)+((1 if self.ar else 2)*2*(2*I(N+1).sqrt()+1)**2*
                          (-self.radial(N+1))/(1-rho)).upper()
    def P(self,m,k): # k in units u
        y=[self.u*(I(x)+t) for x,t in zip(m,k)]
        q=sum(t*t for t in y)
        x=self.r0**2*q
        f=self.sf*(x/2).expneg()
        if not self.ar:
            return [SQ*f*cs(sum(m)),SQ*f*cs(2-sum(m))]
        p=self.pf*(self.r1**2*q/2).expneg()
        return [f,2*f*(3-x)/I(15).sqrt()]+[p*t for t in y]


# Z_j h^1/2 bounds squared. See proof in file header.
def moments(M,j):
    r=M.r1 if M.ar else M.r0
    alpha=1/(4*r**2)
    t=(alpha*M.a**2/4).expneg()
    sig=57*t*(1+t)/(1-t)**3
    if not M.ar:
        sig+=(3*alpha*M.a**2/32).expneg()*(4+16*t/(1-t)**2+8*t/(1-t))
    def mon(r,l):
        x=r**(2*j)
        for i in range(j):
            x*=F(3+2*l+2*i,2)
        x*=F(3,2*j+3) if l==1 else F(1,2*j+1)
        y=1-2*alpha*r**2
        return x*(1+sig/(y**(1+l+j)*y.sqrt()))
    a=mon(M.r0,0)
    if not M.ar:return (a*M.h[0][0]).upper()
    # sum of traces for s, max over p. Different angular blocks separate.
    cross=(M.r0**(2*j)/ (2*j+1))*(3+2*j)/I(15).sqrt()
    for i in range(j):cross*=F(3+2*i,2)
    require(M.h[0][1]<0,'s sign')
    s=a*M.h[0][0]+mon(M.r0,2)*M.h[1][1]+2*cross*M.h[0][1]
    p=mon(M.r1,1)*M.h[2][2]
    return max(s.upper(),p.upper())

def round_up(x,n=10**12):
    return F(math.ceil(x*n),n)

def curvature(M):
    z=[moments(M,j) for j in range(3)]
    return round_up(2*z[1]+2*I(z[0]*z[2]).sqrt().upper(),1000)


# Binary64 proof layer. Error radii apply in Frobenius norm (and thus
# operator norm), unless specified. delta intentionally dwarfs unit roundoff.
U=2.**-52
def up(x):
    x=float(x)
    require(math.isfinite(x) and x>=0,'nonfinite magnitude')
    return x*1.000000001+1e-260

def fn(x):
    require(x.size<500_000_000,'size in norm')
    a=float(np.sum(x*x,dtype=np.float64))
    z=math.sqrt(a)*1.000001+1e-130 # proposal
    require(z*z>a*1.000001+1e-270,"norm bound")
    return up(z)

def gamma(n):
    require(0<n<10**8,'dot size')
    return 2*U*(n+1)

def exact(x):
    return x if type(x)==Ball else Ball(x)

class Ball:
    def __init__(s,x,e=0,f=None):
        s.x=np.asarray(x,dtype=np.float64)
        s.e=up(e)
        s.f=fn(s.x) if f is None else up(f)
    def __add__(s,t):
        t=exact(t)
        require(s.x.shape==t.x.shape,'sum shape')
        return Ball(s.x+t.x,s.e+t.e+U*(s.f+t.f))
    def __sub__(s,t):return s+t.scale(-1)
    @property
    def T(s):return Ball(s.x.T,s.e,s.f)
    def scale(s,q):
        # q rational or exact float, converted once
        z=float(q)
        return Ball(s.x*z,abs(z)*(s.e+(s.e+s.f)*4*U))
    def __matmul__(s,t):
        t=exact(t)
        return Ball(s.x@t.x,s.e*(t.f+t.e)+t.e*s.f+gamma(s.x.shape[1])*s.f*t.f)
    def rows(s,weights):
        # relative rounding of weights <= 8U, exact zeros allowed
        return Ball(weights[:,None]*s.x,abs(weights).max()*(s.e+12*U*(s.e+s.f)))

def sumprod(a,b):
    # a.T @ b with blocking to reduce the depth of the dot
    n=len(a.x)
    require(n==len(b.x),'product')
    width=256
    c=np.zeros((a.x.shape[1],b.x.shape[1]))
    for j in range(0,n,width):
        c+=a.x[j:j+width].T@b.x[j:j+width]
    return Ball(c,a.e*(b.f+b.e)+a.f*b.e+gamma(width+ceil(n,width))*a.f*b.f)

def pd(a):
    # Cholesky is merely a proposal for L in A ~= LL*. Prove PSD after
    # subtracting a safety margin. No assumption on computed pivots needed.
    n=len(a.x)
    pad=up(a.e+gamma(n)*8*n*(a.f+1)+1e-11)
    Z=a.x.copy()
    Z.flat[::n+1]-=pad
    try:L=np.linalg.cholesky(Z)
    except np.linalg.LinAlgError:return False
    # Account for diagonal subtraction even if a computed entry is tiny.
    res=Ball(Z)-(Ball(L)@Ball(L.T))
    return up(res.f+res.e+a.e+2*U*(a.f+n*pad))<pad

# Verified cyclic convolution on the primitive integer coordinates, radix 2.
# Apply exp(-2 pi i j/64) from exact half-angle table. No libm in the kernel.
SOURCE=r"""
struct C {
    double r,i;
    C operator+(C b)const{return {r+b.r,i+b.i};}
    C operator-(C b)const{return {r-b.r,i-b.i};}
    C operator*(C b)const{return {r*b.r-i*b.i,r*b.i+i*b.r};}
};
const int n=64, N=n*n*n;
static void transform(C* x,const C* w) {
    for(int s=1;s<N;s*=n) {
        for(int a=0;a<N;a+=s*n) {
            for(int i=1,j=0;i<n;i++) {
                int b=n/2;
                while (j&b) {j^=b;b>>=1;}
                j|=b;
                if(i<j)for(int t=0;t<s;t++) {
                    C u=x[a+i*s+t];x[a+i*s+t]=x[a+j*s+t];x[a+j*s+t]=u;
                }
            }
            for(int len=1;len<n;len*=2)
            for(int l=0;l<n;l+=2*len)
            for(int j=0;j<len;j++){
                C z=w[j*n/(2*len)];
                C *y=x+a+(l+j)*s;
                for(int t=0;t<s;t++) {
                    C u=y[t],v=y[t+s*len]*z;
                    y[t]=u+v;y[t+s*len]=u-v;
                }
            }
        }
    }
}
extern "C" void start(C *v,const C *w){transform(v,w);}
extern "C" void apply(C *x,const C *v,const C *w){
    transform(x,w);
    for(int i=0;i<N;i++) {
       C t=x[i]*v[i]; x[i]={t.r,-t.i};
    }
    transform(x,w);
    for(int i=0;i<N;i++) x[i].r/=N;
}
"""
def roots():
    c=I(0)
    for j in range(4):c=((1+c)/2).sqrt()
    s=(1-c*c).sqrt()
    x,y=I(1),I(0)
    w=[]
    for j in range(32):
        require(max(x.h-x.l,y.h-y.l)<1<<80,'root')
        w.append([x.mid(),-y.mid()])
        x,y=x*c-y*s,x*s+y*c
    return np.array(w)

def primitive(m):
    return (m.sum(axis=1)[:,None]-m)//2
def address(m):
    g=primitive(m)%64
    return (g[:,0]*64+g[:,1])*64+g[:,2]

def fftlib():
    base=temp.name
    lib=base+'/transform.so'
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-fno-fast-math',
            '-ffp-contract=off','-shared','-fPIC','-x','c++','-','-o',lib],
            input=SOURCE.encode(),check=True,env=dict(os.environ,TMPDIR=base))
    obj=ctypes.CDLL(lib)
    for func,n in [(obj.start,2),(obj.apply,3)]:
        func.argtypes=[ctypes.c_void_p]*n
        func.restype=None
    return obj

def cyclic(M,R,m,d,b):
    # v supported |g|_inf <=15, R supported <=16. So there is no alias.
    require(abs(primitive(m)).max()<=16,'FFT support')
    w=roots()
    lib=fftlib()
    mat=np.zeros((64**3,2))
    a=address(M.vm)
    mat[a,0]=M.vv
    lib.start(mat.ctypes.data,w.ctypes.data)
    loc=address(m)
    g=np.indices((64,)*3).reshape(3,-1).T
    g=np.where(g<32,g,g-64)
    mm=g.sum(1)[:,None]-2*g
    N=(mm*mm).sum(1)
    require(np.array_equal(mm[loc],m),'FFT indices')
    outer=np.ones(len(g),bool)
    outer[loc]=False
    # Layout by rows for efficient blocked Gram products.
    VR=np.empty((len(g),R.x.shape[1]),order='F')
    x=np.empty_like(mat)
    for j in range(R.x.shape[1]):
        x.fill(0.)
        x[loc,0]=R.x[:,j]
        lib.apply(x.ctypes.data,mat.ctypes.data,w.ctypes.data)
        VR[:,j]=x[:,0]
    err=4096*U*b*R.f
    V=Ball(VR[loc],err)
    Z=Ball(np.ascontiguousarray(VR[outer]),err)
    return V,sumprod(Z,Z.rows(1/(1+d*N[outer])))


def poly(M,m,degree):
    # Tensor products of the univariate Taylor coefficients about W/2.
    # For exp(-b(y+t)^2/2), n A_n= -b(y A_{n-1}+A_{n-2}).
    radius=int(abs(m).max())
    def axis(b,base,j):
        table=[]
        for k in range(-radius,radius+1):
            y=I(k)+base
            c=[(b*y**2/2).expneg()]
            for n in range(1,degree+1):
                c.append(-b*(y*c[-1]+(c[-2] if n>1 else 0))/n)
            col=[]
            for n,z in enumerate(c):
                h=c[n-1] if n else I(0)
                f=c[n-2] if n>=2 else I(0)
                col.append((z,z-b*(y*y*z+2*y*h+f),M.u*(y*z+h)))
            for row in col:
                for x in row:require(x.mag()<32 and x.h-x.l<1<<60,'Taylor table')
            table.append([[x.mid() for x in row] for row in col])
        return np.array(table)[radius+m[:,j]].transpose(2,1,0)
    a,b,c=[axis((M.u*M.r0)**2,f,j) for j,f in enumerate((F(1,2),F(1,4),0))]
    if M.ar:
        p,q,r=[axis((M.u*M.r1)**2,f,j) for j,f in enumerate((F(1,2),F(1,4),0))]
    else:
        cos=np.array([cs(i).mid() for i in range(8)])
        C=cos[m.sum(1)%8]
        S=cos[(2-m.sum(1))%8]
    idx=[(i,j,k) for i in range(degree+1) for j in range(degree+1-i)
            for k in range(degree+1-i-j)]
    vals=[]
    for i,j,k in idx:
        x,y,z=a[0,i],b[0,j],c[0,k]
        if M.ar:
            vals.extend([M.sf.mid()*x*y*z,
                (2*M.sf/I(15).sqrt()).mid()*(a[1,i]*y*z+x*b[1,j]*z+x*y*c[1,k]),
                M.pf.mid()*p[2,i]*q[0,j]*r[0,k],
                M.pf.mid()*p[0,i]*q[2,j]*r[0,k],
                M.pf.mid()*p[0,i]*q[0,j]*r[2,k]])
        else:
            t=(SQ*M.sf).mid()*x*y*z
            vals.extend([t*C,t*S])
    for const in (M.sf,M.pf,2*M.sf/I(15).sqrt(),SQ*M.sf,SQ/2):
        require(const.h-const.l<1<<60,'Taylor constant precision')
    # Stronger actual factor checks keep the absolute roundoff small.
    require(max(abs(x).max() for x in (a,b,c))<=3 and
            (not M.ar or max(abs(x).max() for x in (p,q,r))<=6) and
            M.sf.mag()<F(1,5) and M.pf.mag()<F(1,5),'Taylor factors')
    arr=np.array(vals).T.copy()
    return Ball(arr,2e-13*(1+math.isqrt(arr.size))),np.array(idx)

def polynomial_error(M,degree):
    rho=M.u*I(5).sqrt()/4
    dl=rho**(degree+1)/math.factorial(degree+1)*I(moments(M,degree+1)).sqrt()
    return round_up((dl*(2*I(moments(M,0)).sqrt()+dl)).upper(),10**14)

def outside(M,n):
    # Squared Frobenius norm of outer P (without h).
    # Use monotone radial majorant, actual counts through 1400.
    # At larger N, (sqrt(N)-sqrt(5)/2)^2 >= 9 N/10.
    from collections import Counter
    cnt=Counter(map(norm,waves(1400)))
    def bound(N):
        if N<=1400:q=M.u**2*(I(N).sqrt()-I(5).sqrt()/2)**2
        else:q=M.u**2*F(9*N,10)
        x=q*M.r0**2
        require(x.l>=6*D,'projector monotonicity')
        y=M.sf**2*x.expneg()
        if not M.ar:return 2*y
        require(M.r1.l>M.r0.h,'p exponent')
        return y*(1+F(4,15)*(3-x)**2)+M.pf**2*q*(q*M.r1**2).expneg()
    tot=sum(cnt[k]*bound(k) for k in cnt if k>n)
    # For the far tail use majorants x^2 instead of (3-x)^2.
    N=1401
    q=M.u**2*F(9*N,10)
    x=q*M.r0**2
    y=2*M.sf**2*x.expneg()
    if M.ar:y=y*(1+F(4,15)*x**2)+M.pf**2*q*(q*M.r1**2).expneg()
    ratio=(x/N).expneg()*F((N+1)**3,N**3)
    require(ratio.h<D and (I(1400).sqrt()-I(5).sqrt()/2).lower()**2>1260,'tail geometry')
    return round_up((tot+y*2*(2*I(N).sqrt()+1)**2/(1-ratio)).upper(),10**15)

def prepare(M):
    raw=[(m,M.v56(m)) for m in M.trial.mq]
    def fits(m):
        return max(abs(sum(m)-a) for a in m)<=30
    keep=[(m,z) for m,z in raw if fits(m) and z]
    require(keep,'empty potential')
    M.vm=np.array([m for m,z in keep])
    M.vv=np.array([z/2**56 for m,z in keep])
    M.vsum=F(sum(abs(z) for m,z in keep),1<<56)
    M.omitted=F(sum(abs(z) for m,z in raw if not fits(m)),1<<56)
    M.tail0=round_up(M.tail(),10**16)
    # truncation box needn't respect symmetry. Transfer back to v or W
    # with the l1 difference, including for rotated members of W.
    M.loss=M.omitted+M.tail0+F(3*len(raw),2**57)
    M.C2=curvature(M)
    M.k2=M.u**2

# Wedge vertices in quarter units
O,L,K,W,X,B=(0,0,0),(2,2,2),(3,3,0),(4,2,0),(4,0,0),(4,1,1)
wedges=((O,L,K,W),(O,L,B,W),(O,X,B,W))
corners=(O,L,K,W,X,B)

def geometry():
    for v,det in zip(wedges,(12,12,8)):
        for x,y,z in v:
            require(4>=x>=y>=z>=0 and x+y+z<=6,'sector')
        a,b,c=[tuple(y-x for x,y in zip(i,j)) for i,j in zip(v,v[1:])]
        require(norm(a)*norm(b)*norm(c)==det**2 and
                all(not sum(x*y for x,y in zip(i,j)) for i,j in ((a,b),(b,c),(c,a)))
                and norm(v[-1])==20,'volume or orthogonality')
    require([x-2*y+z for x,y,z in corners]==[0,0,-3,0,4,3] and
            [-x+2*y+2*z for x,y,z in corners]==[0,6,3,0,-4,0],'separation')


def step(label,*args):
    print(label,*args, 'cpu %.2f'%time.process_time(),flush=True)

def dense(vm,vv,m):
    # actual differences, no wrapping outside the potential support
    t=int(abs(vm).max())
    n=max(t,2*int(abs(m).max()))
    grid=np.zeros((2*n+1,)*3)
    grid[tuple(vm.T)]=vv
    w=np.empty((len(m),len(m)))
    for i in range(0,len(m),128):
        w[i:i+128]=grid[tuple((m[i:i+128,None]-m).transpose(2,0,1))]
    return w

def coupling(M):
    a=np.array(M.h,float)
    return Ball(a,2*U*fn(a))

def screen(M,beta):
    # Find a strict five-dimensional obstruction at X or Gamma for v.
    # Does not extend a finite calculation to a positive GAP verdict.
    m=np.array(waves(52))
    v=M.trial.mq
    if not v:return
    w=dense(np.array(v),[M.v56(x)/2**56 for x in v],m)
    h=coupling(M)
    for k in ((1,0,0),(0,0,0)):
        P=[[x for x in M.P(tuple(map(int,row)),k)] for row in m]
        require(all(x.h-x.l<1<<70 for row in P for x in row),'P radius')
        p=np.array([[x.mid() for x in row] for row in P])
        z=Ball(p,2*U*fn(p)+1e-22)
        a=Ball(w,2*U*fn(w))+z@h@z.T
        t=Ball(np.diag(((m+k)**2).sum(1))).scale(M.k2.upper())+a
        b=Ball(np.eye(len(m))).scale(beta)-t
        l,r=np.linalg.eigh(-b.x)
        if l[4]<0:
            y=Ball(r[:,:5])
            if pd(y.T@b@y):
                step('strict 5-column obstruction at k/u',k,'for v')
                raise ValueError('vertex test')

def complement(M,m,G,Dm,d,cap,a):
    # Hlocal - cap >= a D on the D-orthogonal complement of R0
    # A finite normalized proposal, then an independent unscaled check.
    N=4
    while N<max(G):
        if (M.k2*(I(N).sqrt()-I(5).sqrt()/2)**2).lower()>cap+a*(1+F(d)*N)+M.vsum+1:
            break
        N+=1
    require(N<max(G) and M.k2.lower()/3>a*F(d),'exterior growth')
    L0=int(np.searchsorted(G,N))
    require(0<L0<=3500,'comparison size')
    block=m[:L0]
    w=dense(M.vm,M.vv,block)
    # lower affine support for |k|^2 at W/2
    kk=16*G[:L0]+2*((4*block+np.array([2,1,0]))@np.array(corners).T).min(1)-5
    dg=kk*(M.k2.mid()/16)-float(cap)-float(a)*Dm[:L0]-float(M.vsum)+abs(w).sum(1)
    A=w.copy()
    A.flat[::L0+1]=dg
    # Constant absolute bound for diagonal and off-diagonal errors.
    require(L0<=3500 and max(G)<=1024 and abs(cap)<10 and M.vsum<100 and
            d<=1 and a<=1 and M.k2.upper()<1 and M.k2.h-M.k2.l<1<<60 and
            abs(kk).max()<40000,'comparison scales')
    A=Ball(A,1e-7)
    root=np.sqrt(Dm[:L0])
    step('complement block',L0,'N',N,'a',a,'cap',cap)
    q,Y=np.linalg.eigh(A.x/root[:,None]/root)
    require((q<.012).sum()<=160,'comparison rank budget')
    Z=Y[:,q<.012]/root[:,None]
    lift=Ball(Z).rows(Dm[:L0])
    require(pd(A+(lift@lift.T).scale(32)),'complement inequality')
    return np.pad(Z,((0,len(m)-L0),(0,0)))

def proposal(M,m,Dm,R0,p,idx,vectors):
    # Only proposes additional columns. First R0 columns kept bit for bit.
    root=np.sqrt(Dm)[:,None]
    mats=[root*R0]
    h=len(M.h)
    for v in (O,X,W,L):
        k=(np.array(v)-[2,1,0])/4
        mats.append((p.x.reshape(len(m),-1,h).transpose(0,2,1)@
                    (k**idx).prod(1))/root)
    for vec in vectors:mats.append(root*vec)
    Q,r=np.linalg.qr(np.column_stack(mats))
    return Ball(np.column_stack([R0,Q[:,R0.shape[1]:]/root]))

def combine(parts,coeff):
    mat=np.asarray([s.x for s in parts])
    n=len(parts)
    require(len(coeff)==n,'combination')
    return Ball(np.dot(coeff,mat.reshape(n,-1)).reshape(mat.shape[1:]),
                sum(abs(float(c))*(p.e+gamma(n)*p.f) for c,p in zip(coeff,parts)))

class Reduction:
    def __init__(s,M,beta,m,G,d,diag,a,R,p,idx):
        s.M,s.beta,s.idx,s.a=M,beta,idx,a
        s.h=coupling(M)
        s.hn=len(M.h)
        s.r=r=R.x.shape[1]
        S=sumprod(R,R.rows(diag))
        defect=S-Ball(np.eye(r))
        require(up(defect.e+defect.f)<1e-8,'independent columns')
        step('D Gram defect',up(defect.e+defect.f),'rank',r)
        V,out=cyclic(M,R,m,d,float(M.vsum))
        step('FFT certified','outer gram norm <=',up(out.e+out.f))
        # Outside the support of R, separate the two terms by 2ab <= a²+b².
        s.out=out.scale(2)
        s.tail=2*M.outer/(1+F(d)*int(G[-1]))
        k2=M.k2.mid()
        Y=[V+R.rows(G).scale(k2),*[R.rows(m[:,j]).scale(2*k2) for j in range(3)],R]
        # include the tiny error of approximating k2 by its midpoint
        for y in Y[:4]:y.e=up(y.e+5*U*(1+abs(k2))*2000*R.f)
        s.Y=[sumprod(R,y) for y in Y]
        s.P=sumprod(R,p)
        s.Z=[[sumprod(y,z.rows(1/diag)) for z in Y] for y in Y]
        s.Q=[sumprod(y,p.rows(1/diag)) for y in Y]
        s.pp=sumprod(p,p.rows(1/diag))
        step('Gram matrices ready')
    def vertex(s,k,alpha):
        # All k dyadic and exactly representable. Monomials rounded with
        # an allowance for the sum of the degrees in the three axes.
        M=s.M
        t=np.array([float(x) for x in k])
        require(all(F(float(x))==y for x,y in zip(t,k)),'vertex precision')
        shift=M.k2*norm(k)-alpha
        c=np.array([1.,*t,shift.mid()])
        dx=shift-I(F(float(c[4])))
        require(dx.mag()<F(1,10**14),'scalar rounding')
        h=s.hn
        A=combine(s.Y,c)
        A.e=up(A.e+1e-14*(s.Y[4].e+s.Y[4].f))
        # fixed order monomials, with no call to floating point pow
        d=t-[.5,.25,0.]
        val=np.ones(len(s.idx))
        for j in range(3):
            for n in range(int(s.idx[:,j].max())):
                val*=np.where(s.idx[:,j]>n,d[j],1.)
        require(s.idx.sum(1).max()<=12,'degree')
        def contract(b):
            x=b.x.reshape(-1,len(val),h).transpose(0,2,1)@val
            # Contract last index grouping. Frobenius bound via Cauchy.
            return Ball(x, (b.e+gamma(len(val)+20)*b.f)*fn(val))
        P=contract(s.P)
        Fh=s.h@P.T
        J=A+P@Fh
        C=combine([z for row in s.Z for z in row],np.outer(c,c).ravel())
        # Include errors in the coefficients of this second contraction.
        require(abs(c).max()<=10,'contraction range')
        C.e=up(C.e+4e-13*sum(y.f+y.e for row in s.Z for y in row))
        B=combine(s.Q,c)
        B.e=up(B.e+1e-14*(s.Q[4].f+s.Q[4].e))
        U1=contract(B)@Fh
        G=contract(contract(s.pp).T)
        G=G+Ball(np.eye(h)).scale(s.tail)
        res=C+U1+U1.T+Fh.T@G@Fh+s.out
        # ||D^-1/2 AR||² - J* (R*DR)^-1 J, upper bound.
        loss=res-(J.T@J).scale(F(10**8,10**8+1))
        return J-loss.scale(1/s.a)


# Regression tests only. No numerical result here enters the proof.
def tests():
    from decimal import Decimal as E, localcontext
    with localcontext() as ctx:
        ctx.prec=105
        pi=E('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148')
        def check(x,y):
            # Exact identities such as zero need not acquire any width.
            require(x.lower()<=F(y)+F(1,10**89) and x.upper()>=F(y)-F(1,10**89),'independent evaluation')
            require(x.h-x.l<1<<65,'wide interval')
        check(PI,pi)
        for f in ('argon-a','diamond-a'):
            raw=open(f+'.xz','rb').read()
            T=Trial(raw)
            M=Model(T)
            ar=M.ar
            a=E('10.04') if ar else E('3.566810')/E('0.529177210903')
            r=E('.4') if ar else E('.34883045')
            r0=E('.31738081') if ar else E('.30455321')
            u=2*pi/a
            om=a**3/4
            c1,c2,Z=(E('-7.1'),E(0),8) if ar else (E('-8.51377110'),E('1.22843203'),4)
            def trig(i):
                return [1,1/E(2).sqrt(),0,-1/E(2).sqrt(),-1,-1/E(2).sqrt(),0,1/E(2).sqrt()][i%8]
            for m in [(1,1,-1),(-2,0,0),(2,2,-2),(5,-3,7),(-12,4,2),(23,13,-17)]:
                q=norm(m)*u*u
                v=2/om*(-q*r*r/2).exp()*(-4*pi*Z/q+
                    (2*pi)**E('1.5')*r**3*(c1+c2*(3-q*r*r)))
                if not ar:v*=2*trig(sum(m))
                h=8*pi/(om*q)
                w=v+h*T.s.get(rep(m),0)*(1 if ar else eps(m))/2**56
                check(M.V(m),v)
                check(M.hartree(m),h)
                check(M.w0(m),w)
                require(M.v56(m)==(round(w*2**56) if norm(m)<=T.nq else 0),'nearest')
                k=(F(1,4),F(1,8),F(1,16))
                y=[u*(i+E(1)/j) for i,j in zip(m,[4,8,16])]
                q=norm(y)
                x=r0*r0*q
                z=4*pi**E('1.25')*(2*r0**3).sqrt()*(-x/2).exp()/(4*pi*om).sqrt()
                if ar:
                    r1=E('.35161921')
                    p=8*pi**E('1.25')*(r1**5/3).sqrt()*(3/(4*pi*om)).sqrt()*(-q*r1*r1/2).exp()
                    vals=[z,z*(3-x)*2/E(15).sqrt(),*[p*i for i in y]]
                else:
                    vals=[E(2).sqrt()*z*trig(i) for i in (sum(m),2-sum(m))]
                for xt,yt in zip(M.P(m,k),vals):check(xt,yt)
            for m in [(1,3,-5),(-2,2,2),(2,0,0),(4,2,0),(-1,-1,-1),(0,0,0)]:
                for perm in itertools.permutations(range(3)):
                    for signs in itertools.product([-1,1],repeat=3):
                        y=tuple(m[i]*signs[i] for i in perm)
                        parity=math.prod(signs)
                        chi=(-1)**((sum(z for z,t in zip(m,signs) if t!=parity)//2)%2)
                        require(trig(sum(y))==chi*trig(sum(m)) and
                            trig(2-sum(y))==parity*chi*trig(2-sum(m)) and
                            M.v56(y)==(1 if ar else chi)*M.v56(m),'D1 and D2')
            # Independent high-precision sum over the actual lattice.
            count={}
            for m in waves(1400):
                N=norm(m)
                if N>T.nq:
                    key=(N,0 if ar else sum(m)%8)
                    count[key]=count.get(key,0)+1
            tsum=E(0)
            for (N,i),multiplicity in count.items():
                q=u*u*N
                x=2/om*(-q*r*r/2).exp()*(-4*pi*Z/q+
                      (2*pi)**E('1.5')*r**3*(c1+c2*(3-q*r*r)))
                tsum+=multiplicity*abs(x if ar else x*2*trig(i))
            tail=M.tail()
            require(F(tsum)<=tail<=F(tsum)+F(1,10**12),'tail sum')
            m=np.array(waves(11))
            pol,idx=poly(M,m,6)
            g=len(M.h)
            for k in [(F(1,2),F(1,4),0),(0,0,0),(1,F(1,2),0)]:
                pv=pol.x.reshape(len(m),-1,g).transpose(0,2,1)@(
                    (np.array([float(t) for t in k])-[.5,.25,0.])**idx).prod(1)
                full=np.array([[x.mid() for x in M.P(tuple(map(int,row)),k)] for row in m])
                require(abs(full-pv).max()<(1e-14 if k[0]==F(1,2) else 1e-8),
                        'projector polynomial cross-check')
            # Full actual convolution on two small test columns with
            # an independent direct integer convolution and outer norm.
            prepare(M)
            cols=np.zeros((len(m),2))
            cols[0,0],cols[1,1],cols[-1,1]=1,.5,-.75
            v,gout=cyclic(M,Ball(cols),m,.375,float(M.vsum))
            sums={}
            for n0 in T.mq:
                for i,j,b in [(0,0,4),(1,1,2),(-1,1,-3)]:
                    key=tuple(x+int(y) for x,y in zip(n0,m[i]))
                    sums.setdefault(key,[0,0])[j]+=b*M.v56(n0)
            denom=1<<58
            expect=np.array([sums.pop(tuple(row),[0,0]) for row in m],float)/denom
            require(fn(v.x-expect)<v.e,'direct convolution')
            b=np.array(list(sums.values()),float)/denom
            gram=b.T@(b/(1+.375*np.array(list(map(norm,sums))))[:,None])
            require(fn(gout.x-gram)<gout.e,'outer convolution Gram')
            step('independent evaluations and symmetry passed',f)
        raw=open('argon-a.xz','rb').read()
        try:Trial(raw[:-3])
        except (ValueError,lzma.LZMAError):pass
        else:raise ValueError('accepted truncated stream')
        def alter(value):
            a=io.BytesIO()
            with zipfile.ZipFile(io.BytesIO(lzma.decompress(raw))) as src,zipfile.ZipFile(a,'w') as z:
                for key in src.namelist():
                    data=src.read(key)
                    if key=='s.npy':
                        x=bytearray(data)
                        v=(value<<1)^(value>>63)
                        x[-8*260::260]=v.to_bytes(8,'little')
                        data=bytes(x)
                    z.writestr(zipfile.ZipInfo(key),data)
            return lzma.compress(a.getvalue())
        try:Trial(alter(1<<62))
        except ValueError as e:require(str(e)=='density','bad field')
        else:raise ValueError('accepted excessive density')
        for data,beta in [(raw,F(3)),(alter(-(40<<56)),F(3,5))]:
            try:screen(Model(Trial(data)),beta)
            except ValueError as e:require(str(e)=='vertex test','negative test')
            else:raise ValueError('missed negative test')
            step('negative control UNKNOWN',hashlib.sha256(data).hexdigest(),beta)


def split(v):
    # Grid 2 in local ordered coordinates. Take monotone paths whose
    # intermediate vertices all stay in 2 >= x1 >= x2 >= x3 >= 0.
    sub=[]
    for x in itertools.product((0,1),repeat=3):
        if x[0]<x[1] or x[1]<x[2]:continue
        for p in itertools.permutations(range(3)):
            a=list(x)
            path=[]
            for j in (-1,*p):
                if j>=0:a[j]+=1
                if a[0]<a[1] or a[1]<a[2]:break
                w=(2-a[0],a[0]-a[1],a[1]-a[2],a[2])
                path.append(tuple(sum(i*z for i,z in zip(w,y))/2 for y in zip(*v)))
            if len(path)==4:sub.append(tuple(path))
    require(len(sub)==8,'subdivision')
    return sub

def lc(M,n):
    return round_up(M.k2.upper()*F(5,16*n*n),10**16)

def mesh(S,cap):
    M=S.M
    counts={}
    cache={}
    total=0
    profile={}
    def threshold(n,slack):
        return S.beta+slack+M.loss+M.pe+(1+M.C2/2)*lc(M,n)
    def H(n,k,slack):
        key=(n,k,slack)
        if key not in cache:
            require(len(cache)<80000 and len(cache)*S.r**2<150000000,'vertex budget')
            cache[key]=S.vertex(k,threshold(n,slack))
        return cache[key]
    def visit(v,n):
        nonlocal total
        A=[]
        for slack in (F(1,20),F(1,25),F(1,50),F(1,100),F(1,1000),F(1,10**7)):
            if threshold(n,slack)>cap:continue
            A=[H(n,k,slack) for k in v]
            # Same 4 forms throughout the closed tetrahedron
            _,q=np.linalg.eigh(sum(y.x for y in A))
            T=Ball(q[:,:4])
            lift=(T@T.T).scale(16)
            if all(pd(y+lift) for y in A):
                counts[n]=counts.get(n,0)+1
                profile[slack]=profile.get(slack,0)+1
                total+=1
                if total%500==0:step('cells',counts,'vertices',len(cache))
                return
        if n>=512:
            step('unresolved',v,'m',n,'diagnostic',[(np.linalg.eigvalsh(y.x)[4],y.e) for y in A])
            raise ValueError('mesh limit')
        for w in split(v):visit(w,n*2)
    for v in wedges:
        visit(tuple(tuple(F(x,4) for x in t) for t in v),1)
        step('cumulative cells',counts,'vertices',len(cache))
    require(sum(F(c,n**3) for n,c in counts.items())==3,'mesh count')
    print('Kuhn dyadic m, number of cells and outward Lc in Ry (5 u^2/(16 m^2))')
    for n in sorted(counts):print(n,counts[n],lc(M,n))
    slack=min(profile)
    print('Ry slack and cell count',[(str(x),profile[x]) for x in sorted(profile)])
    print('smallest certified slack',slack,'Ry')
    print('GAP lower bound',S.beta+slack,'Ry')

def run(raw,beta):
    geometry()
    t=Trial(raw)
    M=Model(t)
    step('trial',t.crystal,'nk',t.nk,'nq',t.nq,'columns',t.r)
    prepare(M)
    step('C2',M.C2,'via P1 moments. Ion tail',M.tail0,'omitted v',M.omitted,'W loss',M.loss)
    screen(M,beta)
    d=.375 if M.ar else .875
    a=F(3,16)
    cap=beta+F(11,100)
    n=500 if M.ar else 300
    m=np.array(waves(n))
    G=(m*m).sum(1)
    diag=1+d*G
    R0=complement(M,m,G,diag,d,cap,a)
    degree=6
    M.pe=polynomial_error(M,degree)
    M.outer=outside(M,n)
    step('P degree',degree,'operator loss',M.pe,'outer squared',M.outer)
    p,idx=poly(M,m,degree)
    R=proposal(M,m,diag,R0,p,idx,[])
    S=Reduction(M,beta,m,G,d,diag,a,R,p,idx)
    for k in corners:
        y=S.vertex(tuple(F(t,4) for t in k),beta+M.loss+M.pe)
        step('proposal diagnostic at',k,'/4',np.linalg.eigvalsh(y.x)[4],'error',y.e)
    mesh(S,cap)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('file')
    ap.add_argument('beta')
    ap.add_argument('--threads',type=int,default=1)
    args=ap.parse_args()
    verdict='UNKNOWN'
    try:
        setup(args.threads)
        if args.file=='selftest':
            tests()
            print('selftest passed')
            return
        with open(args.file,'rb') as f:
            data=f.read((128<<20)+1)
            require(len(data)<=128<<20,'file size')
        beta=F(args.beta)
        print('sha256',hashlib.sha256(data).hexdigest(),'beta prime',beta)
        run(data,beta)
        verdict='PROVED'
    except Exception as exc:
        print(type(exc).__name__,str(exc))
        if os.environ.get('GAP_TRACE') and str(exc)!='vertex test':
            import traceback
            traceback.print_exc()
    if __doc__:
        print(__doc__[__doc__.index('Scope and SPEC issues'):__doc__.index('Proof details')])
        print(__doc__.split('CHECKLIST\n')[-1])
    else:
        print('Run without -OO to display the theorem and software checklist.')
        verdict='UNKNOWN'
    for tag,k in [('process',resource.RUSAGE_SELF),('children',resource.RUSAGE_CHILDREN)]:
        u=resource.getrusage(k)
        print(tag,'CPU seconds %.3f'%(u.ru_utime+u.ru_stime),'max RSS KiB',u.ru_maxrss)
    print(verdict)
if __name__=='__main__':main()
