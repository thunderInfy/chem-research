from compress import *
from numpy.polynomial.chebyshev import chebvander
from scipy.special import roots_legendre
def cube(c,d,t):
 u,v,w=t.T[:,:,None]
 if c=='h':return u*((1-v)*d[1]+v*d[2])+w*np.array([0,0,pi/crystal(c)[0][2,2]])
 return u*((1-v)*d[1]+v*((1-w)*d[2]+w*d[3]))
def chebcoeff(y):
 a=ft.dctn(y,type=1,axes=(0,1,2))/np.prod(np.array(y.shape[:3])-1)
 for i in range(3):
  b=np.moveaxis(a,i,0);b[0]*=.5;b[-1]*=.5
 return a
def evaluate(a,axes):
 for i,x in enumerate(axes):
  b=np.moveaxis(a,i,0)
  b=(chebvander(x,len(b)-1)@b.reshape(len(b),-1)).reshape((len(x),)+b.shape[1:])
  a=np.moveaxis(b,0,i)
 return a
def product(axes):
 return np.stack(np.meshgrid(*axes,indexing='ij'),-1).reshape(-1,3)
def lob(m):return [cos(np.arange(n+1)*pi/n) for n in m]
def frame(c,d,m,H,n):
 axes=lob(m)
 def solve(k):
  a=H[0]+k[0]*H[1]+k[1]*H[2]+k[2]*H[3]
  return la.eigh(a,subset_by_index=[0,n-1],check_finite=False)[1].T
 ref=solve(cube(c,d,np.array([[.5,.5,.5]]))[0])
 ans=[]
 for k in cube(c,d,(1+product(axes))*.5):
  w=solve(k)
  p,s,q=la.svd(ref@w.T)
  ans.append((p@q)@w)
 return chebcoeff(np.array(ans).reshape(tuple(m+1)+ref.shape))
def quad(M,w):
 a=w.reshape(-1,w.shape[-1])
 return (a@M).reshape(w.shape)@w.transpose(0,2,1)
def forms(H,k,w):
 S=quad(H[-1],w); T=quad(H[0],w)
 for i in range(3):T+=quad(H[i+1],w)*k[:,i,None,None]
 return S,T+sq(k)[:,None,None]*S
def cert(c,d,m,H,a):
 axes=lob(2*m+2); k=cube(c,d,(1+product(axes))*.5)
 w=evaluate(a,axes).reshape((-1,)+a.shape[-2:])
 S,T=forms(H,k,w); n=S.shape[-1]
 def coeff(M):return chebcoeff(M.reshape(tuple(2*m+3)+(n,n)))
 eps=la.norm(coeff(S-np.eye(n)),axis=(-2,-1)).sum()
 C=coeff(T)
 hess=np.array([np.sum(np.moveaxis(la.norm(C,axis=(-2,-1)),i,0).sum((1,2))*np.arange(C.shape[i])**2) for i in range(3)])
 D=evaluate(C,lob([40]*3))
 l=np.linalg.eigvalsh(D)
 margin=(pi/40)**2/8*sum(hess)
 return eps,l.min()-margin,l.max()+margin
def integrate(c,d,m,H,R,a):
 # degrees 6m+4, Jacobian degree <=2
 ar=[roots_legendre(i) for i in (3*m+4)]
 axes=[v[0] for v in ar]
 t=(product(axes)+1)*.5
 p=product([v[1] for v in ar]).prod(1)/8*(6*t[:,0]**2*t[:,1] if c=='f' else 2*t[:,0])
 k=cube(c,d,t)
 n,r=a.shape[-2:]
 w=evaluate(a,axes).reshape(-1,n,r)
 S,T=forms(H,k,w); I=np.eye(n);F=S-I
 err=np.sum(p[:,None,None]*F**2)
 E=np.sum(p[:,None,None]*T*(I-F))
 A=w.reshape(-1,r)
 C=A.T@((p[:,None,None]*(I-F))@w).reshape(-1,r)
 # norm(Hw - w T)^2
 b=sq(k)
 res=-np.sum((T@T)*(I-F),axis=(1,2))+2*b*np.trace(T,axis1=1,axis2=2)-b*b*np.trace(S,axis1=1,axis2=2)
 weights=[np.ones(len(k))]
 for i in range(3):
  weights.append(2*k[:,i])
  for j in range(i+1):weights.append((2 if j<i else 1)*k[:,i]*k[:,j])
 for M,v in zip(R,weights):
  res+=v*np.trace(quad(M,w),axis1=1,axis2=2)
 return E,p@res,err,C
def bound(c,m,lim=0,save=True):
 t0=time.time();n=1 if c=='f' else 2
 data=np.load(c+'mat.npz');H,R=data['H'],data['R']
 if lim:H=H[:,:lim,:lim];R=R[:,:lim,:lim]
 m=np.array(m)
 r=H.shape[-1];print(c,r,m,flush=True)
 D=domain(c)
 vol=abs(np.linalg.det(D[:,1:])) if c=='f' else np.ones(1)
 total=np.zeros(3);C=np.zeros((r,r))
 for d,b in zip(D,vol/sum(vol)):
  a=frame(c,d,m,H,n)
  eps,lo,hi=cert(c,d,m,H,a)
  E,res,err,X=integrate(c,d,m,H,R,a)
  print('sector',b,'eps %.4g lo %.6f hi %.6f E %.13f res %.5g err %.5g time %.2f'%(eps,lo,hi,E,res,err,time.time()-t0),flush=True)
  C+=b*X;total+=b*np.array([E,res,err])
 M,rho,v=proxy(c)
 E,res,err=total;energy=2*E-.5*(rho*M.h)@rho
 print('total %.14f res %.8g err %.8g'%(energy,res,err),flush=True)
 if save:np.save(c+'C',C)
if __name__=='__main__':bound(sys.argv[1],list(map(int,sys.argv[2:5])),*map(int,sys.argv[5:]))
