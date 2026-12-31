import numpy as np, scipy.linalg as la, scipy.fft as ft, itertools as it, time, sys
from numpy import pi, cos, exp, sqrt
from scipy.special import erfc
def box(m):
 return np.stack(np.meshgrid(*[np.arange(-i,i+1) for i in m],indexing='ij'),-1).reshape(-1,3)
def sq(g):return np.einsum('ij,ij->i',g,g)
def crystal(c):
 a=sqrt(27.38)
 if c=='f':
  A=3.7*(np.ones((3,3))-np.eye(3)); t=np.zeros((1,3))
  R=[np.diag(s)[:,p] for p in it.permutations(range(3)) for s in it.product([-1,1],repeat=3)]
  S=[np.rint(np.linalg.inv(A.T)@r@A.T).astype(int) for r in R]
 else:
  n={'h':2,'b':3}[c]
  A=a*np.array([[1,0,0],[-.5,sqrt(.75),0],[0,0,n*sqrt(2/3)]])
  t=np.array([1/3,2/3,1/(2*n) if n==2 else 1/3])*np.arange(-1,2,4-n)[:,None]
  S=[]
  for m in range(6):
   for p,z in it.product([0,1],[-1,1]):
    s=np.linalg.matrix_power(np.array([[1,-1,0],[1,0,0],[0,0,1]]),m)@np.eye(3,dtype=int)[[p,1-p,2]]@np.diag([1,1,z])
    if c=='h' or np.allclose((s@t[0]-z*t[0])%1,0,atol=1e-10) or np.max(abs(s@t[0]-z*t[0]-np.rint(s@t[0]-z*t[0])))<1e-9:S.append(s)
 return A,2*pi*np.linalg.inv(A.T),t,abs(la.det(A)),np.array(S)
def ion(c,M=10,u=.5):
 A,B,t,W,S=crystal(c); n=len(t); m=box([M]*3); l=m[np.any(m,1)]
 x=sq(l@B)
 rec=2*pi/W*np.sum(exp(-x/(4*u*u))/x*cos(2*pi*l@t.T).sum(1)**2)
 real=0
 for a,b in it.product(t,repeat=2):
  d=sqrt(sq((m+a-b)@A)); d=d[d>0];real+=.5*np.sum(erfc(u*d)/d)
 return 4*(real+rec-n*u/sqrt(pi)-pi*n*n/(2*W*u*u))
def grid(c,m,z=0,shift=0):
 A,B,t,W,S=crystal(c); z=z or m
 count={}
 for p in it.product(range(m),range(m),range(z)):
  den=2*np.array([m,m,z])
  pts=((2*np.array(p)+[0,0,shift])@S+den//2)%den-den//2
  key=min(map(tuple,pts))
  count[key]=count.get(key,0)+1
 return [(np.array(p)/den,w/(m*m*z)) for p,w in count.items()]
def idx(g,D):return (g%D)@np.array([D[1]*D[2],D[2],1])
def shell(B,A,K):
 g=box(np.ceil(la.norm(A,axis=1)*K/(2*pi)).astype(int))
 return g[sq(g@B)<K*K+1.e-8]
def ext(g,x,t,W):
 q=.04*x
 return 2/W*exp(-q/2)*(-8*pi/x+(2*pi)**1.5*.008*(-9.11202340+1.69836797*(3-q)))*cos(2*pi*g@t.T).sum(1)
class Model:
 def __init__(self,c,K,D,Q):
  A,B,t,W,S=crystal(c);self.c=c;self.A=A;self.B=B;self.t=t;self.W=W;self.n=len(t)
  D=np.array(D); self.D=tuple(D);self.vol=D.prod()
  g=shell(B,A,Q);g=g[np.any(g,axis=1)]
  x=sq(g@B);self.g=g;self.x=x;self.v=ext(g,x,t,W);self.h=8*pi/W/x
  self.ig=idx(g,D)
  assert len(np.unique(self.ig))==len(g)
  self.K=K
  # orbit representative, possible sign from glide
  rep=np.arange(len(g));sg=np.ones(len(g)); allow=np.ones(len(g))
  rev=np.zeros(self.vol,int);rev[self.ig]=rep
  for s in S:
   ii=rev[idx(g@s,D)]
   sign=1
   if c=='h' and abs((s@t[0]-s[2,2]*t[0])[0]%1-.5)<.3:sign=np.where(g[:,2]%2,-1,1)
   sg=np.where(ii<rep,sign,sg)
   rep=np.minimum(ii,rep)
   if c=='h':allow[(rep==ii)&(sg!=sign)]=0
  self.rep=rep; self.sg=sg;self.fac=allow/np.bincount(rep)[rep]
  assert np.max(abs(self.sym(self.v)-self.v))<1e-10
  self.base=shell(B,A,K+2.6)
 def sym(self,f):
  return self.fac*self.sg*np.bincount(self.rep,weights=f*self.sg)[self.rep]
 def pot(self,v):
  a=np.zeros(self.vol); a[self.ig]=v
  return ft.rfftn(a.reshape(self.D)).real.copy()
 def sub(self,k):
  x=sq((self.base+k)@self.B); mask=x<self.K**2
  g=self.base[mask]; i=idx(g,self.D)
  return x[mask],i,g
 def fft(self,U,i):
  a=np.zeros((len(U),self.vol));a[:,i]=U
  return ft.rfftn(a.reshape((len(U),)+self.D),axes=(1,2,3),overwrite_x=True)
 def ifft(self,a):
  return ft.irfftn(a,s=self.D,axes=(-3,-2,-1),overwrite_x=True).reshape(-1,self.vol)
 def solve(self,k,V,U=None,tol=1e-8,num=0):
  x,i,g=self.sub(k)
  n=num or self.n
  if U is None:
   U=cos(2*pi*(g+k)@self.t.T).T/(1+x)**2
   if self.n>1: U[0]=np.sin(2*pi*(g+k)@self.t[0])/(1+x)**2
   if num>self.n: U=np.vstack((U,np.eye(1,len(x),np.argmin(x))))
  def H(a):return x*a+self.ifft(self.fft(a,i)*V)[:,i]
  def orth(a):return la.solve_triangular(la.cholesky(a@a.T,lower=True),a,lower=True)
  u=orth(U);hu=H(u)
  for j in range(100):
   e,b=la.eigh(u@hu.T,subset_by_index=[0,n-1]); w=b.T@u; hw=b.T@hu
   r=hw-e[:,None]*w; err=np.sqrt(np.sum(r*r/(1+x))/n)
   if err<tol:break
   if len(u)>=9*n:u=w;hu=hw
   a=r/(x+1.0)
   a-=a@u.T@u
   a=orth(a)
   u=np.vstack((u,a));hu=np.vstack((hu,H(a)))
  else: print("solver",k,err)
  return w,e,err,j
 def run(self,grid,tol=2e-9,initial=None,save=None):
  t0=time.time(); print(self.c,self.K,self.D,len(self.g),len(grid),flush=True)
  U=[None]*len(grid); F=[]; X=[]
  rho=2*cos(2*pi*self.g@self.t.T).sum(1)/(1+self.x/9)**2 if initial is None else initial
  for j in range(50):
   v=self.v+self.h*rho; V=self.pot(v)
   r=np.zeros(V.shape); band=0; nj=0; eig=[]
   for l,(k,b) in enumerate(grid):
    u,e,err,nit=self.solve(k,V,U[l],max(tol*.1,min(1.e-4,change*.005)) if j else 1.e-4)
    U[l]=u; band+=b*sum(e);nj+=nit;eig.append(e)
    x,i,g=self.sub(k); f=self.fft(u,i)
    r+=2*b*(f.real**2+f.imag**2).sum(0)
   out=self.sym(self.ifft(r.astype(complex))[0,self.ig])
   d=out-rho; change=la.norm(d*np.sqrt(self.h))
   E=2*band-.5*np.dot(rho*self.h,rho); up=E+.5*change**2
   print('%2d %19.13f %19.13f %10.3g %5d %.2fs'%(j,E,up,change,nj,time.time()-t0),flush=True)
   if change<tol:break
   F.append(d*sqrt(self.h));X.append(rho+.7*d)
   if len(F)>8:F.pop(0);X.pop(0)
   M=np.array(F)@np.array(F).T; a=la.solve(M+np.eye(len(M))*1e-27,np.ones(len(F)))
   rho=a@np.array(X)/sum(a)
  print('band range',np.min(eig),np.max(eig),'I',ion(self.c),'total',(E+2*ion(self.c))/self.n,flush=True)
  if save:np.savez(save,g=self.g,rho=rho,E=E,eig=eig)
  return E,rho,U
def init(m,name):
 a=np.load(name+'.npz'); g=a['g'];rho=a['rho']; f=np.zeros(m.vol);ok=np.all(abs(g)*2<m.D,axis=1)
 f[idx(g[ok],m.D)]=rho[ok]
 return f[m.ig]
def model(c,K,D,Q):
 return Model(c,K,[D,D,ft.next_fast_len(round({'f':1,'h':1.64,'b':2.45}[c]*D),real=True)],Q)
if __name__=='__main__':
 c,K,D,Q,m,z,shift,name,start,tol=sys.argv[1:]
 M=model(c,float(K),int(D),float(Q));M.run(grid(c,int(m),int(z),int(shift)),float(tol),init(M,start) if start!='-' else None,name)
