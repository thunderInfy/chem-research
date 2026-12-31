from main import data,build
import numpy as np
from scipy.special import ellipkm1,ellipe,roots_legendre
import time

def pairs(n):
    t,w=roots_legendre(n)
    t=(t+1)/2
    a,b=np.meshgrid(t,t)
    return a.ravel(),b.ravel(),np.outer(w,w).ravel()/4
def check(n,L):
    R,a,s,d=data('5')
    f,b=float(R)/2,2*float(a)
    t,u,wx=pairs(n)
    dx=L*t**4
    dX=dx*(1-u*u)**4
    wx*=32*L*t**3*dx*u*(1-u*u)**3*np.exp(-b*(dx+dX))
    v,w,wy=pairs(n)
    def phi(v): return v**4*(35+v*(-84+v*(70-20*v)))
    y=2*phi(v)-1
    Y=y+(1-y)*phi(w)
    yy=4*phi(v)*phi(1-v)
    YY=4*phi(1-v)*phi(1-w)*(phi(v)+phi(1-v)*phi(w))
    wy*=280*(v*(1-v))**3*(2*phi(1-v))*140*(w*(1-w))**3
    x,X=1+dx,1+dX
    # Separate x,X powers from y,Y powers
    def matrices(P):
        c={tuple(map(int,k)):float(v.numerator)/float(v.denominator) for k,v in P.terms()}
        row=sorted({(i,j) for i,k,j,h,p in c})
        col=sorted({(k,h) for i,k,j,h,p in c})
        A=np.array([x**i*X**j for i,j in row]).T
        B=np.array([y**k*Y**h for k,h in col])
        out=[]
        for p in range(P.degrees()[4]+1):
            C=np.array([[float(c.get((i,k,j,h,p),0)) for k,h in col] for i,j in row])
            out.append((np.ascontiguousarray(A@C),B))
        return out
    polys=[matrices(P) for P in build('5')]
    def block(I):
        r1=f*np.sqrt((dx[I]*(2+dx[I]))[:,None]*yy)
        r2=f*np.sqrt((dX[I]*(2+dX[I]))[:,None]*YY)
        dz=f*(x[I,None]*y-X[I,None]*Y)
        low=(r1-r2)**2+dz*dz
        high=(r1+r2)**2+dz*dz
        C=(low+high)/2
        M={-1:2/np.pi*ellipkm1(low/high)/np.sqrt(high),0:1.,
           1:2/np.pi*ellipe(1-low/high)*np.sqrt(high),2:C}
        for k in (1,2,3):
            M[k+2]=(2*(k+1)*C*M[k]-k*(low*high)*M[k-2])/(k+2)
        D=(dx[I]*(2+dx[I]))[:,None]+yy
        G=(dX[I]*(2+dX[I]))[:,None]+YY
        wt=wx[I,None]*wy*D*G
        U,S,F,J=([A[I]@B for A,B in poly] for poly in polys)
        V=[q+g/D+h/G for q,g,h in zip(S,F,J)]
        # W=r exp(a sum x) (H-Eref)u
        W=[V[0]]+[q-ref*z for q,z in zip(V[1:],U)]
        def prod(P,Q,shift):
            return np.sum(wt*sum(a*b*M[i+j+shift] for i,a in enumerate(P)
                                for j,b in enumerate(Q)))
        return np.array([prod(U,U,0),prod(U,W,-1),prod(W,W,-1),prod(U,W,0),prod(U,U,1)])
    ref=-1.16
    blocksize=max(1,64000//len(y))
    N,H,T,S,A=sum(block(slice(i,i+blocksize)) for i in range(0,len(x),blocksize))
    e=H/N
    return N*4*(2*np.pi)**2*f**6*np.exp(-2*b),ref+e,(T-2*e*S+e*e*A)/N
if __name__=='__main__':
    for n,L in [(k,10) for k in (16,24,32,40,48,56,64)]+[(64,8),(64,12)]:
        t=time.time()
        print(n,L,*['%.16g'%a for a in check(n,L)],round(time.time()-t,2),flush=True)
