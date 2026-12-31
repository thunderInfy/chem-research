import json, sys, time
from math import factorial
from functools import lru_cache
from flint import arb, ctx, fmpq as Q, fmpq_poly as Poly, fmpq_mpoly_ctx
rs='4 5 6 2 1.6 1.35 1.3 1.2 0.9'.split()
def data(name):
    d=json.load(open('src/chemcert/twoel/certificates/h2-depth-R'+name+'.json'))
    return (*map(Q,(d['R'],d['exponent'],d['s'])),d)
ring=fmpq_mpoly_ctx.get(('x','y','X','Y','r'))
x,y,X,Y,r=ring.gens()
D=x*x-y*y
G=X*X-Y*Y
def build(name):
    R,a,s,d=data(name)
    f=R/2
    U=0
    for m,n,j,k,p,c in d['terms']:
        U+=c*(x**m*y**j*X**n*Y**k+x**n*y**k*X**m*Y**j)*r**p
    U=U/d['denominator']
    def dx(P): return P.derivative(0)-a*P
    def dy(P): return P.derivative(1)
    V=U.derivative(4)
    S=(s+r/R)*U-r*V.derivative(4)-2*V
    Zp=(x-y)*(r*r/f**2+(x+y)**2-(X+Y)**2)/4
    Zm=(x+y)*(r*r/f**2+(x-y)**2-(X-Y)**2)/4
    F=-r*((dx((x*x-1)*dx(U))+dy((1-y*y)*dy(U)))/(2*f*f)+2*x*U/f)
    F-=(Zp+Zm)*dx(V)+(Zp-Zm)*dy(V)
    return U,S,F,F.compose(X,Y,x,y,r)
def fourier(P,shift,f):
    # results indexed by parity (0 or -1) and nonnegative Fourier mode
    A=f*f*(x*x+y*y+X*X+Y*Y-2-2*x*y*X*Y)
    B=f*f*(x*x-1)*(1-y*y)*(X*X-1)*(1-Y*Y)
    parts={}
    for (i,k,j,h,p),c in P.terms():
        n=(p+shift+1)//2
        parts.setdefault((p+shift-2*n,n),{})[i,k,j,h,0]=c
    z=0*x
    for e in (0,-1):
        mode=[]
        for n in reversed(range(1+max((n for q,n in parts if q==e),default=-1))):
            old=mode+[z,z]
            mode=[A*old[m]-B*old[m+1]*(1+(m==0))-(f*f*old[m-1] if m else 0)
                  for m in range(len(mode)+1)]
            mode[0]+=ring.from_dict(parts.get((e,n),{}))
        for m,Pm in enumerate(mode):
            if e or not m: yield e,m,Pm
z=Poly([0,1])
T=z*z-1
cache=lru_cache(None)
@cache
def leg(l,m):
    # A = T^m P_l^(m);  T^m Q_l^(m) = A h - B
    if m:
        A,B=leg(l,m-1)
        return T*A.derivative()-2*(m-1)*z*A, T*B.derivative()-2*(m-1)*z*B+A
    if not l: return Poly([1]),Poly([])
    if l==1: return z,Poly([1])
    return tuple(((2*l-1)*z*p-(l-1)*q)/l for p,q in zip(leg(l-1,0),leg(l-2,0)))
@cache
def angular(l,m,k):
    H=(-1)**m*leg(l,m)[0]
    return sum((v*Q(2,i+k+1) for i,v in enumerate(H.coeffs()) if (i+k)%2==0),Q(0))
@cache
def pole(l,m):
    # integral y^k H(y)/D, k=(l-m)%2, times t
    W=(-1)**m*leg(l,m)[0]*z**((l-m)%2)
    p=Poly([])
    for i,c in enumerate(W.coeffs()):
        for j in range(0,i,2):
            p-=c*Q(2,j+1)*z**(i-j-1)
    return p,2*W
def anti(P,b):
    v=P.coeffs()
    c=Q(0)
    for i in reversed(range(len(v))):
        c=v[i]=(v[i]+(i+1)*c)/b
    return Poly(v)
@cache
def radial(l,m,j,b):
    A,B=leg(l,m)
    C=anti(z**j*A,b)
    K=anti(z**j*B+C//T,b)
    return -C(1)*B,C(1)*A,B*C-A*K,-C(1)*A/2,C(-1)*A/2

def project(P,den,l,m):
    # P,den lists of (powers,coef); second list carries 1/D
    # output q^j coefficients polynomial in t plus h(t) times polynomial; t premultiplied
    out={}
    par=(l-m)%2
    for (i,k,j,h,_),c in P:
        if h%2!=par or h<l-m or k<l-m: continue
        w=angular(l,m,h)*angular(l,m,k)
        if w:
            a=out.setdefault(j,[{},{}])[0]
            a[i+1]=a.get(i+1,0)+c*w
    for (i,k,j,h,_),c in den:
        if h%2!=par or h<l-m: continue
        assert k==par
        a=out.setdefault(j,[{},{}])[1]
        a[i]=a.get(i,0)+c*angular(l,m,h)
    p,q=pole(l,m)
    def make(d):
        return Poly([d.get(i,0) for i in range(1+max(d,default=-1))])
    for j,(d,e) in out.items():
        v=make(e)
        yield j,make(d)+p*v,q*v

def coeff(P,shift,f,b,den=None):
    # moment rows: e h^(0,1,2), e² h^(0,1), e I- h^(0,1), e I+ h^(0,1)
    out=[Poly([]) for i in range(9)]
    extra={} if den is None else {(e,m):p for e,m,p in fourier(den,shift,f)}
    for e,m,p in fourier(P,shift,f):
        d=extra.pop((e,m),0*x)
        if d:
            a,d=divmod(d.compose(y,x,X,Y,r),-D)
            p+=a.compose(y,x,X,Y,r)
            d=d.compose(y,x,X,Y,r)
        top=max(p.degrees()[3],d.degrees()[3])+m if e else 0
        u,w=list(p.terms()),list(d.terms())
        for l in range(m,top+1):
            scale=Q((-1)**m*(2*l+1)*(1+(m>0)),1)*Q(factorial(l-m),factorial(l+m))**2/f
            for j,p0,p1 in project(u,w,l,m):
                if not e:
                    c=anti(z**j,b)(1)
                    out[0]+=c*p0
                    out[1]+=c*p1
                else:
                    for k,v in zip((0,1,3,5,7),radial(l,m,j,b)):
                        out[k]+=scale*v*p0
                        if p1: out[k+1]+=scale*v*p1
    assert not extra
    return out
def moments(b,n,step,cut):
    b=arb(b)
    mat=[[arb(0) for i in range(n)] for k in range(9)]
    for i in range(-cut*step,cut*step+1):
        w=arb(i)/step
        v=(-w).exp()
        u=(w-v).exp()
        t=1+u
        h=((2+u)/u).log()/2
        e=(-b*u).exp()
        im=-(-b*u).ei()
        ip=-(-b*(u+2)).ei()*(2*b).exp()
        vec=[1,h,h*h,e,e*h,im,im*h,ip,ip*h]
        power=[u*(1+v)*e/(step*t)]
        for i in range(1,n): power.append(power[-1]*t)
        for row,c in zip(mat,vec):
            for i,a in enumerate(power): row[i]+=a*c
    return mat
def integrate(table,arr):
    return sum(sum(a*c for a,c in zip(row,p.coeffs())) for row,p in zip(table,arr))
def solve(name,params):
    start=time.time()
    R,a,s,d=data(name)
    b,f=2*a,R/2
    U,S,F,J=build(name)
    N=D*G*U**2
    H=U*(D*G*S+2*G*F)
    W=D*G*S**2+4*G*S*F+2*F*J
    arrays=[coeff(P,k,f,b) for P,k in [(N,0),(H,-1),(N,1),(H,0)]]
    arrays.append(coeff(W,-1,f,b,2*G*F**2))
    radial.cache_clear()
    n=max(len(p) for arr in arrays for p in arr)
    print(name,n,'coeff',round(time.time()-start,2),flush=True)
    for bits,step,cut in params:
        ctx.prec=bits
        table=moments(b,n,step,cut)
        norm,energy,rn,rh,rw=[integrate(table,v) for v in arrays]
        E=energy/norm
        tau=(rw-2*E*rh+E*E*rn)/norm
        vol=(2*arb.pi())**2*f**6*(-2*arb(b)).exp()
        if cut==7:
            total=sum(abs(c*a) for row,p in zip(table,arrays[-1])
                      for a,c in zip(row,p.coeffs()))
            print(name,'coeff magnitude ratio',float(total/(norm*tau)))
        print(name,bits,step,cut,*[v.str(110,radius=False) for v in (norm*vol,E,tau)],
            'bits',norm.rel_accuracy_bits(),E.rel_accuracy_bits(),tau.rel_accuracy_bits(),
            round(time.time()-start,2),flush=True)
if __name__=='__main__':
    for name in sys.argv[1:] or rs:
        solve(name,[(384,8,5),(384,16,5),(384,32,5),(384,32,6),
                    (256,32,6),(512,32,6),(512,52,6),(512,52,7)])
