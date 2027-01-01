from evals import *
from scipy.special import gamma
G=np.eye(5); G[0,1]=G[1,0]=np.sqrt(.6)
def moments():
    d=np.linalg.cholesky(D)
    c=[]
    for j in range(5):
        t=.35161921**(2*j)*gamma(2.5+j)/gamma(2.5)*3/(2*j+3)
        H=np.eye(5)*t
        for i,l in itertools.product(range(2),repeat=2):
            H[i,l]=.31738081**(2*j)*gamma(1.5+i+l+j)/np.sqrt(gamma(1.5+2*i)*gamma(1.5+2*l))/(2*j+1)
        c.append(np.sqrt(np.linalg.eigvalsh(d.T@H@d)[-1]))
    print('moments',c,1+c[1]**2+c[0]*c[2],(c[4]*c[0]+4*c[3]*c[1]+3*c[2]**2)/12)
class Count:
    def __init__(self):
        self.m=m=model(380,'r380')
        self.M=M=63
        self.ind=lambda z:(z%M)@np.array([M**2,M,1])
        keep=m.q2[m.ix]<=400.
        v=np.zeros(M**3)
        v[self.ind(m.z[keep])]=m.V[m.ix[keep]]
        self.v=v;self.L=abs(v).sum()
        self.fx=rfftn(v.reshape((M,)*3)).real
        self.vv=irfftn(self.fx**2,s=(M,)*3).ravel()
        self.all=bcc(29/b+1.2)
        print('l1',self.L,'hartree tail omitted',norm(m,np.where(m.q2>400,m.rho,0)))
    def test(self,k,cut,mu=.60):
        M=self.M;c=cut-mu-self.L
        assert c>0 and cut<64
        q=(self.all+k)*b;t=square(q)
        mask=t<cut; z=self.all[mask];N=len(z)
        g=self.ind(z)
        idx=np.zeros((N,N),int)
        for a0 in z.T:idx=M*idx+((a0[:,None]-a0)%M)
        V=self.v[idx]
        L=proj(q[mask],t[mask])
        H=G+1.e-7*np.eye(5)-L@L.T
        W=np.zeros((5,M**3))
        i=(t>=cut)&(t<=(20+np.sqrt(cut)+1e-7)**2)
        W[:,self.ind(self.all[i])]=proj(q[i],t[i])
        Z=rfftn(W.reshape((5,M,M,M)),axes=(1,2,3))*self.fx
        B=irfftn(Z,s=(M,)*3,axes=(1,2,3)).reshape(5,-1)[:,g]
        A=V+(V@V.T-self.vv[idx])/c
        C=L-B/c
        A+=C.T@np.linalg.solve(np.linalg.inv(D)+H/c,C)
        A.flat[::N+1]+=t[mask]-mu
        return N,eigh(A,subset_by_index=[4,4],eigvals_only=True,overwrite_a=True)[0]
def check():
    moments()
    obj=Count()
    for c in [30,35,40,45,50,55]:
        if c>obj.L+1:
            t=time.time()
            print(c,[obj.test(np.array(k),c) for k in [[0.,0,0],[.5,.5,.5],[1.,.25,0]]],time.time()-t)
def count(n,cut,mu=.60):
    t=time.time()
    obj=Count();v=[]
    for i,k in enumerate(grid(n)[0]):
        N,x=obj.test(k,cut,mu)
        v.append(x)
        if i%10==0:print(i,N,min(v),time.time()-t)
    print('final',len(v),min(v),np.argmin(v),max(v),time.time()-t)
