from main import rs,data,arb,ctx,Q
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
def start(R,h,seed):
    R=float(R)
    n=np.arange(seed)
    l=h+2*n
    def c(l): return (l+1.)/np.sqrt(np.maximum(1,(2*l+1)*(2*l+3)))
    def lowest(d,e):
        return eigh_tridiagonal(d,e[:-1],eigvals_only=True,select='i',select_range=(0,0))[0]
    def ang(p):
        return lowest(l*(l+1)-p*p*(c(l)**2+c(l-1)**2),-p*p*c(l)*c(l+1))
    def fun(p):
        k=n+1-R/p
        return lowest((2*n+1)*k+4*p*n-n+2*p+p*p-2*R,-(n+1)*k)+ang(p)
    p=brentq(fun,.28*R,1.1*R)
    return arb(p),arb(float(ang(p)))
def level(R,h,nx,ny,bits,rep,seed):
    ctx.prec=bits
    p,L=start(R,h,seed)
    R=arb(R)
    def c2(l): return Q((l+1)**2,(2*l+1)*(2*l+3))
    def eqs(p,L):
        def run(rad,N):
            w=wp=wL=0
            for i in reversed(range(N)):
                if rad:
                    k=i+1-R/p
                    dk=R/p**2
                    d=(2*i+1)*k+4*p*i-i+2*p+p*p-2*R+L
                    dp=(2*i+1)*dk+4*i+2+2*p
                    e=i**2*(k-1)**2
                    ep=2*i**2*(k-1)*dk
                else:
                    l=h+2*i
                    a=c2(l)+c2(l-1)
                    d=l*(l+1)-p*p*a-L
                    dp=-2*p*a
                    e=p**4*c2(l-2)*c2(l-1)
                    ep=4*e/p
                t=d-w
                tp=dp-wp
                tL=(1 if rad else -1)-wL
                if i:
                    assert t>0,(R,h,i,rad,t,p,L)
                    w=e/t
                    wp=(ep-w*tp)/t
                    wL=-w*tL/t
            return t,tp,tL
        return run(True,nx),run(False,ny)
    for i in range(rep):
        (u,a,b),(v,c,d)=eqs(p,L)
        det=a*d-b*c
        p,L=(p+(v*b-u*d)/det).mid(),(L+(u*c-v*a)/det).mid()
    u,v=eqs(p,L)
    assert abs(u[0])+abs(v[0])<arb('1e-45')
    return -2*(p/R)**2
if __name__=='__main__':
    for name in rs:
        R=data(name)[0]
        for args in [(32,12,224,5,48),(64,12,224,5,48),(128,12,224,5,48),(128,24,224,5,48),
                     (256,24,224,5,48),(512,24,224,5,48),(512,40,224,5,48),(512,40,320,5,48),
                     (512,40,320,7,48),(512,40,320,7,64)]:
            print(name,*args,*[level(R,h,*args).str(60,radius=False) for h in range(2)],flush=True)
