from flint import arb as A, arb_mat as Mat, arb_series as Series, ctx, fmpq as Q, fmpq_poly as Poly
from functools import cache
from math import factorial as fac
import time, sys
ctx.prec=448
zero=A(0)
def radial(p):
    K=ctx.prec+32
    ctx.cap=K
    assert p==2 and K==480
    types=[(a,i) for a in range(3) for i in range(-int(a>0),2)]
    pairs=[(a,b,i,j) for a,i in types for b,j in types if a<=1 and a+b<=2]
    S={(q,a,i):zero for q in (1,2) for a,i in types}
    T={k:zero for k in pairs}
    # z^i (-log z)^j
    weights=[[A(fac(j))/(i+1)**(j+1) for i in range(K+2)] for j in range(3)]
    def integral(F):
        return sum(sum(x*y for x,y in zip(f.coeffs(),w))
                   for f,w in zip(F,weights))
    def primitive(F):
        a=F[0].integral()
        if len(F)==1: return [a]
        b=F[1].integral()
        return [a+Series([x/i if i else 0 for i,x in enumerate(b.coeffs())]),b]
    def product(F,G):
        H=[Series([0])]*(len(F)+len(G)-1)
        for i,f in enumerate(F):
            for j,g in enumerate(G): H[i+j]=H[i+j]+f*g
        return H
    import os,ast
    path="cache"+str(float(p))+"_"+str(ctx.prec)
    if os.path.exists(path):
        S,T=[{k:A(v) for k,v in D.items()} for D in ast.literal_eval(open(path).read())]
    u=A(0)
    while u< K and not os.path.exists(path):
        d=3*u/8 if not u.is_zero() else A(1)/4
        X=Series([1+u,d])
        L=(X+1).log()-((X-1).log() if not u.is_zero() else d.log())
        E=(-(X-1)*p).exp()
        J=X.inv()
        W=[ [Series([1])], [L] if not u.is_zero() else [L,Series([1])] ]
        W.append(product(W[1],W[1]))
        P={}
        for q in (1,2):
            for a,i in types:
                H=d*(E if q==1 else E*E)*[1,X,J][i]
                P[q,a,i]=[H*w for w in W[a]]
        B={(a,i):primitive(P[1,a,i]) for a,i in types if a<2}
        I={k:integral(f) for k,f in P.items()}
        for a,b,i,j in pairs:
            T[a,b,i,j]+=S[1,a,i]*I[1,b,j]+integral(product(B[a,i],P[1,b,j]))
        for k in S: S[k]+=I[k]
        u+=d
    if not os.path.exists(path):
        open(path,"w").write(repr([{k:str(v) for k,v in D.items()} for D in (S,T)]))
    if u.is_zero(): assert len(S)==16
    else: assert u>=K
    err=A(0,A(2)**(130-K))
    for dic in (S,T):
        for k in dic: dic[k]+=err
    @cache
    def single(q,a,i):
        if i<=1: return S[q,a,i]
        n=i-2
        return (i*single(q,a,i-1)+q*p*single(q,a,n)
                -(n*single(q,a,n-1) if n else 0)
                -(2*a*single(q,a-1,n) if a else 0))/(q*p)
    @cache
    def tri(a,b,i,j):
        if max(i,j)<=1: return T[a,b,i,j]
        D=single(2,a+b,i+j)-single(2,a+b,i+j-2)
        if i>=2:
            return (i*tri(a,b,i-1,j)+p*tri(a,b,i-2,j)-D
                -((i-2)*tri(a,b,i-3,j) if i>2 else 0)
                -(2*a*tri(a-1,b,i-2,j) if a else 0))/p
        return (j*tri(a,b,i,j-1)+p*tri(a,b,i,j-2)+D
                -((j-2)*tri(a,b,i,j-3) if j>2 else 0)
                -(2*b*tri(a,b-1,i,j-2) if b else 0))/p
    return single,tri
X=Poly([0,1])
U=X*X-1
@cache
def leg(n):
    if n==0: return Poly([1]),Poly([])
    if n==1: return X,Poly([1])
    return tuple(((2*n-1)*X*f-(n-1)*g)/n for f,g in zip(leg(n-1),leg(n-2)))
def terms(P,a=0,shift=0):
    return [(a,i+shift,A(c)) for i,c in enumerate(P.coeffs()) if c]
@cache
def parts(n,m):
    P,W=leg(n)
    R=P
    # U^m d^m Q = R L/2 - V
    V=W
    for k in range(m):
        V=U*V.derivative()-2*k*X*V+R
        R=U*R.derivative()-2*k*X*R
        P=P.derivative()
    assert R==U**m*P
    return R,R/2,-V,(-U)**m*P
@cache
def angular(n,m,j,d):
    P=parts(n,m)[3]*X**j
    if not d:
        return A(sum(c/Q(i+1) for i,c in enumerate(P.coeffs()) if i%2==0))
    return P/2, -sum((c*X**(i-2-r)/(r+1) for i,c in enumerate(P.coeffs())
                       if i%2==0 for r in range(0,i,2)), Poly([]))
@cache
def radialparts(n,m,j,d,out):
    P,G,H,_=parts(n,m)
    if not d: return terms(G,1)+terms(H) if out else terms(P)
    L,B=angular(n,m,j,1)
    if out: return terms(G*L,2,-1)+terms(H*L,1,-1)+terms(G*B,1)+terms(H*B)
    return terms(P*L,1,-1)+terms(P*B)
@cache
def factor(n,m):
    return A(Q((-1)**m*(2*n+1)*fac(n-m)**2,fac(n+m)**2))
def moments(p):
    S,T=radial(p)
    @cache
    def right(n,m,out,a,i,k):
        return sum(c*(T(a,b,i,k+r) if out else T(b,a,k+r,i))
                   for b,r,c in radialparts(n,m,0,0,out))
    @cache
    def two(n,m,i,j,k,d):
        return factor(n,m)*sum(c*right(n,m,1-out,a,i+r,k)
               for out in (0,1) for a,r,c in radialparts(n,m,j,d,out))
    @cache
    def one(i,j,d):
        if j%2: return zero
        if not d: return S(1,0,i)/(j+1)
        return S(1,1,i+j-1)/2-sum(S(1,0,i+j-2-r)/(r+1) for r in range(0,j,2))
    @cache
    def F(i,j,k,l,n,d=0,m=0):
        if (j+l)%2: return zero
        if d and j>=2:
            return F(i+2,j-2,k,l,n,1,m)-F(i,j-2,k,l,n,0,m)
        if not d and (j,i)>(l,k):
            return F(k,l,i,j,n,0,m)
        if n==0: return zero if m else one(i,j,d)*one(k,l,0)
        if n==-1:
            return sum(two(r,m,i,j if d else 0,k,d)*angular(r,m,l,0)*
                       (1 if d else angular(r,m,j,0))
                       for r in range(m+l%2,m+1+(l if d else min(j,l)),2))
        if m:
            sub=F(i,j,k,l,n-2,d,m+1)
            for a,b,c,e in shifts:
                sub+=(-1)**((a+b+c+e)//2)*F(i+a,j+b,k+c,l+e,n-2,d,m-1)
        else: sub=2*F(i,j,k,l,n-2,d,1) if n%2 or n>=4 else zero
        return (F(i+2,j,k,l,n-2,d,m)+F(i,j+2,k,l,n-2,d,m)
                +F(i,j,k+2,l,n-2,d,m)+F(i,j,k,l+2,n-2,d,m)
                -2*(F(i,j,k,l,n-2,d,m)+F(i+1,j+1,k+1,l+1,n-2,d,m))-sub)
    from itertools import product
    shifts=list(product((0,2),repeat=4))
    return F
from flint import fmpq_mpoly_ctx
import numpy as np
C=fmpq_mpoly_ctx.get(('x','y','z','w','t'))
x,y,z,w,t=C.gens()
D=x*x-y*y
D2=z*z-w*w
def swap(P):return P.compose(z,w,x,y,t)
def partsH(P,b):
    Px=P.derivative(0)-b*P
    Py=P.derivative(1)
    Pt=P.derivative(4)
    B=(t*t+x*x+y*y-z*z-w*w)/2
    Z=x*y-z*w
    T=-t*((x*x-1)*(Px.derivative(0)-b*Px)+2*x*Px+
          (1-y*y)*Py.derivative(1)-2*y*Py)/2
    T-=(x*B-y*Z)*Px.derivative(4)+(x*Z-y*B)*Py.derivative(4)
    T-=D*(t*Pt.derivative(4)+2*Pt)/2
    return T, D*P/2-2*x*t*P, D*t*P/2
def basis(deg,nmax):
    for d in range(deg+1):
        for n in range(min(nmax,d)+1):
            for m in range(0,d-n+1,2):
                for j in range(m+1):
                    for i in range(d-n-m+1):
                        k,l=d-n-m-i,m-j
                        if (i,j)<(k,l):continue
                        P=(x-1)**i*y**j*(z-1)**k*w**l*t**n
                        yield P if (i,j)==(k,l) else P+swap(P)
def gram(F,b,bases):
    start=time.time()
    H=[partsH(P,b) for P in bases]
    keys=sorted({m for L in H for P in L for m in P.monoms()})
    print('size',len(H),len(keys))
    @cache
    def q(i,j,k,l,n):
        return 2*(F(i,j,k+2,l,n-1,1)-F(i,j,k,l+2,n-1,1))
    def entry(u,v):
        i,j,k,l,n=u
        a,c,r,s,m=v
        return q(i+a,j+c,k+r,l+s,n+m)+2*F(i+r,j+s,k+a,l+c,n+m-1)
    G=Mat([[entry(u,v) for v in keys] for u in keys])
    print('moments',time.time()-start,F.cache_info())
    def row(P):
        L=P.to_dict()
        return [L.get(v,0) for v in keys]
    M=Mat([row(P) for group in zip(*H) for P in group])
    def cross(P,v):
        i,j,k,l,n=v
        return sum(2*A(coeff)*(F(i+a,j+c,k+r+2,l+s,n+m-1)
                    -F(i+a,j+c,k+r,l+s+2,n+m-1))
                   for (a,c,r,s,m),coeff in P.terms())
    J=Mat([[cross(P,v) for v in keys] for P in bases])
    def tofloat(V):
        R=np.array([float(a) for a in V.entries()]).reshape(V.nrows(),-1)
        return R
    old=ctx.prec
    ctx.prec=112
    G=tofloat(M*G*M.transpose())
    J=tofloat(J*M.transpose())
    ctx.prec=old
    print('grams',time.time()-start)
    return G,J
def optimize(data,h,steps=3):
    from scipy.linalg import eigh
    G,J=data
    n=len(J)
    k=J.shape[1]//n
    T,V,N=np.split(J,k,axis=1)
    scale=1/np.sqrt(N.diagonal())
    def rescale(M): return M*scale[:,None]*scale
    H=rescale(T+h*V)
    N=rescale(N)
    e,c=eigh(H,N,subset_by_index=[0,0])
    e,c=e[0],c[:,0]
    for _ in range(steps):
        B=G.reshape(k,n,k,n)
        weights=np.array([1,h,-e])
        M=rescale((weights@B.transpose(1,3,0,2))@weights)
        c=np.linalg.solve(M,N@c)
        c/=np.sqrt(c@N@c)
        e=c@H@c
    return c*scale,e/h**2+0.5/h,c@M@c/h**3
def certify(F,b,bases,c,h):
    P=sum(int(round(float(v)*2**55))*p for v,p in zip(c,bases))/2**55
    T,V,N=partsH(P,b)
    B=T+h*V
    def integrate(U,d=0):
        return sum(A(coeff)*F(i,j,k,l,n-1,d) for (i,j,k,l,n),coeff in U.terms())
    norm=integrate(P*P*D*D2*t)
    e=2*integrate(P*B*D2)/norm
    E=e/A(h*h)+1/A(2*h)
    r=Q(round(float(e)*2**48),2**48)
    W=B-r*N
    def form(L,M):
        return 2*(integrate(L*M*D2,1)+integrate(L*swap(M)))
    tau=(form(W,W)-2*(e-A(r))*form(W,N)+(e-A(r))**2*form(N,N))/(norm*A(h**3))
    return norm,E,tau
if __name__=='__main__':
    F=moments(A(2))
    if sys.argv[1]=='gram':
        G,J=gram(F,Q(1),list(basis(6,2)))
        np.savez("g162",G=G,J=J)
