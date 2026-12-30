from solve import *

# integrate c^(2k) (S+c^2)^(a-1/2) dc with common denominator
denom=w**40*S**20
@cache
def ic(k,a):
    if k:
        u,v=ic(k-1,a+1)
        return (denom*w**(2*a+1) if a>=0 else denom.right_shift(-2*a-1)) / (2*a+1)-Q(2*k-1,2*a+1)*u, -Q(2*k-1,2*a+1)*v
    if a==0:
        return Poly(),denom/2
    if a<0:
        u,v=ic(0,a+1)
        return ((2*a+2)*u-denom.right_shift(-2*a-1))//S/(2*a+1), ((2*a+2)*v)//S/(2*a+1)
    u,v=ic(0,a-1)
    return (denom*w**(2*a-1)+(2*a-1)*S*u)/(2*a), (2*a-1)*S*v/(2*a)

@cache
def kernel(i,p):
    # coeffs of integral t^i (p+1)|t-d|^p from -1 to 1
    if p==-1: return 2*w**i
    a=Poly()
    for j in range(p+1):
        term=Poly([Q(1-(-1)**(i+j+1),i+j+1)])
        if p%2:
            term=((-1)**(i+j+1)+1-2*w**(i+j+1))/(i+j+1)
        a+=comb(p,j)*(-w)**(p-j)*term
    return (p+1)*a

def cm(j):
    return Q(comb(2*j,j),4**j)

@cache
def outer(k,p):
    # y^k conditional moment times A^p then integrate t kernel
    d=defaultdict(Poly)
    for j in range(k//2+1):
        f=(-S)**j*w**(k-2*j)
        g=sum((q*kernel(i,p) for i,q in enumerate(f.coeffs()) if q),Poly())
        for v,q in enumerate(g.coeffs()):
            if q:
                for i,c in enumerate(f.coeffs()):
                    if c: d[v,i]+=c*q*cm(j)*comb(k,2*j)*f*(-1)**j
    return d

@cache
def inner(l,v):
    # moment of Y^l times (projection)^v, as fn of c and X
    d=defaultdict(Poly)
    if (l+v)%2: return d
    for j in range(v//2+1):
        f=(-S)**j*w**(v-2*j)
        g=2*(f.left_shift(l).integral())(1)*comb(v,2*j)*cm(j)
        for i,q in enumerate(f.coeffs()):
            if q: d[i]+=q*g*(-1)**j*f
    return d

@cache
def angular(k,l,p):
    d=defaultdict(lambda:[Poly(),Poly()])
    if p%2==0:
        for v in range(p+1):
            for j,f in inner(k,p-v).items():
                for i,g in inner(l,v).items():
                    for m,c in enumerate(g.coeffs()):
                        d[m][0]+=Q((p+1)*(-1)**v*comb(p,v),i+j+1)*c*f
        return {(m,0):pair[0] for m,pair in d.items()}
    for (v,j),f in outer(k,p).items():
        for i,g in inner(l,v).items():
            a=p-k-v
            assert (i+j)%2==0
            u,b=ic((i+j)//2,(a+1)//2)
            for m,coeff in enumerate(g.coeffs()):
                if coeff:
                    d[m][0]+=coeff*u*f
                    d[m][1]+=coeff*b*f
    ans={}
    for m,pair in d.items():
        for t,pol in enumerate(pair):
            quotient,rem=divmod(pol,denom)
            assert not rem,(k,l,p,m,t)
            ans[m,t]=quotient
    return ans

def second(T,h,b):
    T=T+T.compose(X,x,Y,y,r,z)
    poly=defaultdict(Poly)
    for (i,j,k,l,p,_),c in T.terms():
        for (m,t),f in angular(k,l,p-1).items():
            poly[t,j+m]+=c*h**(p-1)*f.left_shift(i)
    out=[[Poly(),Poly()] for _ in range(2)]
    for (t,j),f in poly.items():
        a=tail(w**j,b)
        out[0][t]+=f*a(1)
        out[1][t]-=f*a
    return out

def exact(out,b):
    ans=F(0)
    for i,(p,q) in enumerate(out,1):
        d=b*i
        a=tail(q,d)
        v=(a-a(-1))//(w+1)-(a-a(1))//(w-1)
        ans+=tail(p+v,d)(1)+a(-1)*F(2*d).exp()*F(2*d).expint(1)+a(1)*(F(2*d).log()+F.const_euler())
    return ans
if __name__=='__main__':
    h,a,U,A,B,C=trial('1.4')
    start=time.time()
    rows=[second(T,h,2*a) for T in [r*U**2*D*J,U*(A*D*J+B*J+C*D)]]
    print(time.time()-start)
    for bits in [128,192,256]:
        ctx.prec=bits
        n,e=[exact(row,2*a) for row in rows]
        print(bits,n*(2*F.pi())**2*h**6*F(-4*a).exp(),e/n)
