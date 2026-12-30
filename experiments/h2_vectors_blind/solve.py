from flint import arb as F, fmpq as Q, fmpq_poly as Poly, fmpq_mpoly_ctx, ctx
from math import factorial as fac, comb
from functools import cache
from collections import defaultdict
import json,time,sys,random

ctx.threads=1
ring=fmpq_mpoly_ctx.get(tuple('xXyYrz'))
x,X,y,Y,r,z=ring.gens()
D=x*x-y*y
J=X*X-Y*Y
G=x*x+X*X+y*y+Y*Y-2-2*x*X*y*Y

def trial(tag):
    data=json.load(open('h2-depth-R'+tag+'.json'))
    R=Q(data['R'])
    h=R/2
    a=Q(data['exponent'])
    U=A=B=ring.constant(0)
    for m,n,j,k,p,c in data['terms']:
        f=Q(c,data['denominator'])*(x**m*X**n*y**j*Y**k + x**n*X**m*y**k*Y**j)
        dx=f.derivative(0)-a*f
        dy=f.derivative(2)
        lap=(x*x-1)*(dx.derivative(0)-a*dx)+2*x*dx+(1-y*y)*dy.derivative(2)-2*y*dy
        U=U+f*r**p
        A=A+(1+r/R)*f*r**p
        B=B-r**(p+1)*(lap/(2*h*h)+2*x*f/h)
        if p:
            A=A-p*(p+1)*f*r**(p-1)
            for s in [-1,1]:
                B=B-p*r**(p-1)*(dx+s*dy)*(x-s*y)*((x+s*y)**2-(X+s*Y)**2+r*r/(h*h))/4
    C=B.compose(X,x,Y,y,r,z)
    return h,a,U,A,B,C

def products(U,A,B,C):
    yield r*U**2*D*J
    yield U*(A*D+2*B)*J
    for L in [A, A+r*U, A-r*U]:
        yield (L*D+4*B)*L*J+2*B*C
    yield 2*B*B*J

def split(T,h):
    out=[{},{}]
    for (i,j,k,l,p,_),c in T.terms():
        out[p%2][i,j,k,l,p//2,0]=c
    return [ring.from_dict(d).compose(x,X,y,Y,h*h*(G-2*z),z) for d in out]

w=Poly([0,1])
S=w*w-1
@cache
def PQ(n,m):
    # S^m times ordinary derivatives, Q represented by P*log/2 + T
    if m:
        p,t=PQ(n,m-1)
        return S*p.derivative()-2*(m-1)*w*p, S*t.derivative()-2*(m-1)*w*t-p
    p=Poly.legendre_p(n)
    t=-sum((Poly.legendre_p(j-1)*Poly.legendre_p(n-j)/j for j in range(1,n+1)),Poly())
    return p,t

@cache
def angle(k,n,m,t,den):
    f=Poly.legendre_p(n)
    for i in range(m):
        f=f.derivative()
    f=(f*(-S)**((t+m)//2)).left_shift(k)
    if not den:
        return sum((2*f[i]/(i+1) for i in range(0,len(f),2)),Q(0))
    assert all(f[i]==0 for i in range(1,len(f),2))
    # x times y integral with denominator, regular and log
    a=Poly()
    for i in range(2,len(f),2):
        a-=f[i]*Poly([Q(2,i-j) if j%2 else 0 for j in range(i)])
    return a,f

def tail(f,b):
    a=[Q(0)]*(len(f)+1)
    for i in reversed(range(len(f))):
        a[i]=(f[i]+(i+1)*a[i+1])/b
    return Poly(a)
@cache
def potential(b,n,m,t,j):
    p,u=PQ(n,m)
    g=(S**((t-m)//2)).left_shift(j)
    A=tail(g*p,b)
    d=(A-A(-1))//(w+1)-(A-A(1))//(w-1)
    B=tail(g*u+d/2,b)
    # channels 1, log, exp(-bt), Eminus, Eplus
    return u*A(1), p*(A(1)/2), p*B-u*A, -p*(A(1)/2), p*(A(-1)/2)

def reduce(T,h,b,den=False):
    out=[Poly() for _ in range(10)]
    for even,V in enumerate(split(T,h)):
        group=defaultdict(list)
        for (i,j,k,l,_,t),c in V.terms():
            if even and (t%2 or l%2): continue
            group[t,l].append((i,j,k,c))
        for t in sorted(set(g[0] for g in group)):
            for m in ([0] if even else range(t%2,t+1,2)):
                fc=Q(comb(t,(t-m)//2),2**t)
                nmax=max(l+t for tt,l in group if tt==t)
                for n in ([0] if even else range(m,nmax+1)):
                    factor=fc
                    if not even:
                        factor*=(-1)**m*(1+(m>0))*(2*n+1)*Q(fac(n-m),fac(n+m))**2/h
                    # integrate Y, collect x powers
                    block=defaultdict(lambda:defaultdict(Q))
                    for tt,l in group:
                        if tt!=t or (l+n-m)%2 or l+t<n: continue
                        v=angle(l,n,m,t,False)*factor
                        if not v: continue
                        for i,j,k,c in group[t,l]:
                            block[j,k][i]+=v*c
                    radial=defaultdict(lambda:[Poly(),Poly()])
                    for (j,k),d in block.items():
                        f=Poly([d[i] for i in range(max(d)+1)])
                        if den:
                            aa,bb=angle(k,n,m,t,True)
                            radial[j][0]+=aa*f
                            radial[j][1]+=bb*f
                        else:
                            radial[j][0]+=angle(k,n,m,t,False)*f*w
                    s=S**((t-m)//2)
                    for j,ab in radial.items():
                        if even:
                            pot=(Poly([tail(s.left_shift(j),b)(1)]),)
                        else:
                            pot=potential(b,n,m,t,j)
                        for u,f in enumerate(ab):
                            if f:
                                f=f*s
                                for ch,g in enumerate(pot):
                                    out[ch+u*5]+=f*g
    out[1]+=out[5]
    out[5]=Poly()
    return out
def quad(rows,h,b,bits,M,lo,hi):
    from flint import arb_poly
    ctx.prec=bits
    rows=[[arb_poly([F(q) for q in p.coeffs()]) for p in row] for row in rows]
    ans=[F(0)]*len(rows)
    c=F(2*b).exp()
    for i in range(-lo*M,hi*M+1):
        t=F(Q(i,M)).exp()
        x=t+1
        l=(t+2).log()-F(Q(i,M))
        z=(-b*t).exp()
        v=[F(1),l,z,(b*t).expint(1),c*(b*(t+2)).expint(1)]
        v+= [u*l for u in v]
        for j,row in enumerate(rows):
            ans[j]+=z*t/x*sum((p(x)*u for p,u in zip(row,v) if len(p)),F(0))
    N,H,T,P,MN,B=[f/M for f in ans]
    if M>=40 and lo>=200 and hi>=6:
        eps=F(0,'1e-43')
        N,H,T,P,MN,B=[f+eps for f in (N,H,T,P,MN,B)]
    E=H/N
    tau=(T+B-E*(P-MN)/2+E*E*((P+MN)/2-T))/N
    return N*(2*F.pi())**2*h**6*F(-2*b).exp(),E,tau

