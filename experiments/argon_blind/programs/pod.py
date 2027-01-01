from core import *
def model(cut,path,M=None):
    m=Model(cut,M);m.fixed=True
    m.start(path)
    return m
def sample(cut,n,start,out,tol=2.e-8):
    m=model(cut,start); Xs=[]; t0=time.time()
    for k in grid(n)[0]:
        op=Op(m,k)
        e,x,it=op.solve(tol=tol); Xs.extend(x)
        print(round(time.time()-t0,2),k,e,it)
    np.savez(out,X=Xs,z=op.z)
def lift(op,src):
    with np.load(src+'.npz') as d:
        old=d['z']; X=d['X']
    i=op.m.index(op.z); j=op.m.index(old)
    o=np.argsort(i); idx=o[np.searchsorted(i[o],j).clip(0,len(i)-1)]
    good=(op.z[idx]==old).all(axis=1)
    C=np.zeros((len(X),len(i))); C[:,idx[good]]=X[:,good]
    return C
def orth(X):
    return np.linalg.qr(X.T,mode='reduced')[0].T.copy()
def projectors(q,K):
    return np.array([proj(t,square(t)) for k in K for t in [q+k*b]])
def solve(A,T,P,K,nb=4):
    es=[]; xs=[]
    for k,p in zip(K,P):
        h=A+p.T@D@p
        for c,t in zip(k,T):h+=c*t
        e,x=eigh(h,subset_by_index=[0,nb-1],check_finite=False,overwrite_a=True)
        es.append(e+b*b*k.dot(k));xs.append(x.T)
    return np.array(es),np.array(xs)
def column(V,X):
    return [((X*v)@X.T) for v in V]
def batches(n,d=10):
    for i in range(0,n,d):yield slice(i,min(n,i+d))
class Pod:
    def __init__(self,m,X):
        self.m=m; self.op=op=Op(m,np.zeros(3)); self.X=X
        self.T0=(X*op.T)@X.T
        self.T=column(2*b*b*op.z.T,X)
        self.F=None
    def cache(self):
        M=self.m.M; s=(M,M,M//2+1)
        self.F=np.empty((len(self.X),)+s,dtype=complex)
        for sl in batches(len(self.X)):self.F[sl]=self.op.fft(self.X[sl])
        self.F=self.F.view(float).reshape(len(self.X),-1)
    def prepare(self,n,typ='p'):
        self.K,self.w=grid(n,typ=typ); self.P=self.getP(self.K)
    def getP(self,K):
        q=b*self.op.z
        P=[]
        for sl in batches(len(K),32):
            pp=projectors(q,K[sl]).reshape(-1,len(q))
            P.append(pp@self.X.T)
        return np.vstack(P).reshape(len(K),5,-1)
    def local(self):
        if self.F is not None:
            f=self.m.fx.copy()*(2/self.m.M**3);f[:,:,0]*=.5
            f=np.repeat(f.ravel(),2)
            return (self.F*f)@self.F.T
        C=np.empty_like(self.X)
        for sl in batches(len(self.X)):
            x=self.X[sl];C[sl]=self.op.apply(x)-x*self.op.T-(x@self.op.P.T)@self.op.DP
        return C@self.X.T
    def density(self,R):
        den=np.zeros_like(self.m.fx)
        if self.F is not None:
            tmp=R@self.F
            den=np.einsum('ij,ij->j',self.F,tmp).reshape(-1,2).sum(axis=1).reshape(den.shape)
        else:
            d,U=eigh(R);Z=U[:,d>1.e-15].T@self.X
            for sl in batches(len(Z)):
                den+=np.einsum('i,ijkl->jkl',d[d>1.e-15][sl],abs(self.op.fft(Z[sl]))**2)
        return self.m.sym(den)
    def run(self,A,nb=4):
        e,x=solve(A,self.T,self.P,self.K,nb)
        S=2*self.w@e[:,:4].sum(axis=1)
        u=x[:,:4].reshape(-1,len(A))
        R=(u.T*np.repeat(2*self.w,4))@u
        return S,e,R,x
    def sc(self,n,out,tol=1.e-7,itmax=18,save=True):
        m=self.m; t0=time.time()
        self.prepare(n); hist=[]
        for j in range(itmax):
            Vp=self.local(); A=self.T0+Vp
            S,e,R,x=self.run(A)
            r=self.density(R)
            f=r-m.rho
            H=.5*((m.H*m.mult*r)@r);V=(m.L*m.mult)@r
            E0=S-(Vp*R).sum()
            E=E0+V+H; B=S-.5*((m.H*m.mult*m.rho)@m.rho)
            err=np.sqrt(.5*((m.H*m.mult*f)@f))
            print('%2d %7.2f %10.3g %17.13f %17.13f %9.2g %.11f'%(j,time.time()-t0,err,E,B,E-err**2-B,e[0,3]))
            if save:np.savez(out,rho=r,keys=m.keys,E=E,B=B,V=V,H=H,E0=E0,S=S,es=e,K=self.K,w=self.w,old=m.rho,err=err)
            if err<tol:break
            hist.append((m.rho,f));hist=hist[-8:]
            F=np.array([x[1] for x in hist]); G=(F*(m.H*m.mult))@F.T
            c=np.linalg.solve(G+np.eye(len(G))*G[-1,-1]*1.e-13,np.ones(len(G)))
            m.update((c/c.sum())@(np.array([x[0] for x in hist])+.65*F))
        return B,A,R,x
def trial():
    m=model(100,'s180')
    p=Pod(m,orth(lift(Op(m,0),'x100')));p.cache()
    B,A,R,x=p.sc(12,'r100',1.e-9)
    print('R',np.sqrt(np.maximum(eigh(R)[0],0)))
    for n in [3,4,5,6,7,8,10,12,14,16,18,20,24,28]:
        t=time.time()
        p.prepare(n)
        S,e,R,x=p.run(A)
        print(n,len(p.K),S-.5*((m.H*m.mult*m.rho)@m.rho),e[:,3].max(),time.time()-t)
