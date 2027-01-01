import numpy as np, time,itertools,sys
from scipy.fft import rfftn,irfftn
from scipy.linalg import eigh
a=10.04; b=2*np.pi/a; W=a**3/4
def square(X):return np.einsum('ij,ij->i',X,X)
def bcc(R):
    m=int(np.ceil(R/2))
    z=np.mgrid[-m:m+1,-m:m+1,-m:m+1].reshape(3,-1).T*2
    z=np.vstack((z,z+1))
    return z[square(z)<=R**2+1e-9]
def grid(n,full=False,typ='p'):
    if typ=='p': z=bcc(n*1.2)
    else:
        z=np.mgrid[-n:n+1,-n:n+1,-n:n+1].reshape(3,-1).T
    h=np.abs(z); t=h.sum(axis=1)
    sel=(t*2<=3*n)&(h.max(axis=1)<=n)
    z=z[sel]; h=h[sel]; t=t[sel]
    w=1/(1+(t*2==3*n)*np.where(h.min(axis=1)==0,2,1)+(h.max(axis=1)==n))
    if not full:
        z,idx=np.unique(np.sort(h)[:,::-1],axis=0,return_inverse=True)
        w=np.bincount(idx,weights=w)
    assert abs(w.sum()-n**3*(1 if typ=='p' else 4))<1.e-8
    return z/n, w/w.sum()
def loc(q2):
    return np.where(q2>0,2/W*np.exp(-.08*q2)*(-32*np.pi/np.maximum(1.e-10,q2)-7.1*(2*np.pi)**1.5*.4**3),0)
def proj(q,q2):
    def s(r):return (2*np.sqrt(np.pi)*r)**1.5/np.sqrt(W)*np.exp(-.5*r*r*q2)
    r=.31738081; t=.35161921; p=s(r)
    return np.vstack((p,p*(3-r*r*q2)*(2/np.sqrt(15)),q.T*(s(t)*np.sqrt(2)*t)))
h=2*np.array([[10.24948699,-2.16984522],[-2.16984522,5.60251627]])
D=np.diag([0.,0.]+[2*4.97880101]*3); D[:2,:2]=h
class Model:
    def __init__(self,cut,M=None):
        self.cut=cut; R=np.sqrt(cut)/b
        self.pool=bcc(R+1.2)
        if M is None:M=next(i for i in [9,15,21,25,27,33,35,39,45,49,55,63,75,81,99] if i>4*R/np.sqrt(3))
        self.M=M
        z=bcc(2*R)
        self.z=z
        t=np.sort(np.abs(z),axis=1)
        key=(t@np.array([1,100,10000]))
        self.keys,idx,self.ix,self.mult=np.unique(key,return_index=True,return_inverse=True,return_counts=True)
        self.q2=square(z[idx])*b*b
        self.L=loc(self.q2); self.H=8*np.pi/W/np.maximum(self.q2,1.e-10); self.H[0]=0.
        self.gi=self.index(z)
        self.rho=np.zeros(len(idx)); self.rho[0]=8
        self.update(self.rho)
    def index(self,z):return (z%self.M)@np.array([self.M**2,self.M,1])
    def update(self,rho):
        self.rho=rho; self.V=self.L+self.H*rho
        c=np.zeros(self.M**3)
        np.add.at(c,self.gi,self.V[self.ix])
        self.fx=rfftn(c.reshape((self.M,)*3)).real.copy()
    def map(self,keys,rho):
        ix=np.searchsorted(keys,self.keys).clip(0,len(keys)-1)
        return np.where(keys[ix]==self.keys,rho[ix],0)
    def start(self,path):
        with np.load(path+'.npz') as d:self.update(self.map(d['keys'],d['rho']))
    def sym(self,den):
        c=irfftn(den,s=(self.M,)*3).ravel()
        return np.bincount(self.ix,c[self.gi],minlength=len(self.keys))/self.mult
class Op:
    def __init__(self,m,k):
        self.m=m; q=(m.pool+k)*b; s=square(q); idx=np.where((square(m.pool)*b*b if getattr(m,"fixed",False) else s)<=m.cut+1.e-10)[0]
        self.z=m.pool[idx]; self.gi=m.index(self.z)
        self.T=s[idx]; self.P=proj(q[idx],self.T)
        self.DP=D@self.P
    def fft(self,X):
        M=self.m.M
        c=np.zeros((len(X),M**3)); c[:,self.gi]=X
        return rfftn(c.reshape((-1,M,M,M)),axes=(1,2,3))
    def apply(self,X):
        M=self.m.M; c=self.fft(X); c*=self.m.fx
        y=irfftn(c,s=(M,)*3,axes=(1,2,3),overwrite_x=True).reshape((len(X),-1))[:,self.gi].copy()
        return y+self.T*X+(X@self.P.T)@self.DP
    def dense(self,n):
        idx=np.argsort(self.T)[:n]; g=self.z[idx]
        M=self.m.M; v=irfftn(self.m.fx,s=(M,)*3).ravel()
        A=v[self.m.index(g[:,None,:]-g[None,:,:])]+self.P[:,idx].T@self.DP[:,idx]
        A.flat[::len(A)+1]+=self.T[idx]
        return A,idx
    def solve(self,X=None,nb=4,tol=1.e-8,show=False):
        if X is None:
            A,idx=self.dense(110)
            X=np.zeros((nb,len(self.T)))
            X[:,idx]=eigh(A,subset_by_index=[0,nb-1])[1].T
        Y=self.apply(X)
        for it in range(100):
            e,U=eigh(Y@X.T,subset_by_index=[0,nb-1],check_finite=False)
            x=U.T@X; y=U.T@Y
            r=y-e[:,None]*x
            r/=(self.T+2)
            err=np.sqrt(square(r))
            if show:print(it,e,err)
            if err.max()<tol:return e,x,it+1
            if len(X)>=nb*9:X=x;Y=y
            p=r[err>tol*.2]
            p-= (p@X.T)@X
            p-= (p@X.T)@X
            d,v=eigh(p@p.T)
            good=d>d[-1]*1.e-13
            p=(v[:,good]/np.sqrt(d[good])).T@p
            Y=np.vstack((Y,self.apply(p))); X=np.vstack((X,p))
        raise ValueError((e,err))
def scf(cut,n,path='test',start=None,tol=1.e-9,full=False,typ='p',M=None):
    t0=time.time()
    m=Model(cut,M)
    if start:m.start(start)
    K,w=grid(n,full,typ); Xs=[None]*len(K)
    print('params',cut,n,len(K),m.M,len(m.keys),flush=True)
    hist=[]; etol=1.e-4
    for j in range(45):
        den=np.zeros_like(m.fx); E0=S=nit=0; es=[]
        for i,(k,wi) in enumerate(zip(K,w)):
            op=Op(m,k)
            e,x,it=op.solve(Xs[i],tol=etol); Xs[i]=x
            den+=2*wi*np.sum(abs(op.fft(x))**2,axis=0)
            E0+=2*wi*(square(x.T)@op.T+((x@op.P.T)*(x@op.DP.T)).sum())
            S+=2*wi*sum(e); nit+=it
            es.append(e)
        r=m.sym(den)
        f=r-m.rho
        H=.5*((m.H*m.mult*r)@r)
        V=(m.L*m.mult)@r
        E=E0+V+H; B=S-.5*((m.H*m.mult*m.rho)@m.rho)
        err=np.sqrt(.5*((m.H*m.mult*f)@f))
        print('%2d %10.3f %4g %8.1g %8.1g %17.13f %17.13f %9.2g %8.5f'%(j,time.time()-t0,nit,etol,err,E,B,E-err**2-B,max(row[3] for row in es)))
        np.savez(path,rho=r,keys=m.keys,E=E,B=B,V=V,H=H,E0=E0,S=S,es=es,K=K,w=w,old=m.rho,err=err)
        if err<tol and etol<=tol*.1:break
        hist.append((m.rho,f));hist=hist[-9:]
        F=np.array([x[1] for x in hist]); A=(F*(m.H*m.mult))@F.T
        c=np.linalg.solve(A+np.eye(len(A))*A[-1,-1]*1.e-12,np.ones(len(A)))
        m.update((c/c.sum())@(np.array([x[0] for x in hist])+.65*F))
        etol=max(tol*.1,min(etol,err*.02))
    print(E0,V,H,S)
