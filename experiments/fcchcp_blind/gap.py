from he import *
def domain(c):
 if c=='f':
  O,X,L,W,K,U=2*pi/7.4*np.array([[0,0,0],[1,0,0],[.5,.5,.5],[1,.5,0],[.75,.75,0],[1,.25,.25]])
  return np.array([[O,L,K,W],[O,L,U,W],[O,X,U,W]])
 a=sqrt(27.38); r=2*pi/a
 # reciprocal generators (1,1/sqrt3),(0,2/sqrt3)
 return np.array([[[0,0,0],[.5,1/sqrt(12),0],[2/3,0,0]]])*r
def vertices(c):
 d=domain(c).reshape(-1,3)
 if c=='h':d=np.vstack((d,d+[0,0,pi/crystal(c)[0][2,2]]))
 return np.unique(d,axis=0)
def proxy(c):
 M=model(c,2,72,40)
 rho=init(M,c+'3')
 return M,rho,M.v+M.h*rho
def gap(c,R=8,L=2.5,beta=.05):
 M,rho,v=proxy(c); A,B,t=M.A,M.B,M.t
 corners=vertices(c)
 # include if lower bound min_k T < R^2
 g=shell(B,A,R+2); G=g@B
 x=sq(G); x0=x+2*np.min(G@corners.T,axis=1)
 order=np.argsort(x0); order=order[x0[order]<R**2]
 g=g[order];G=G[order];x=x[order];x0=x0[order];n=np.sum(x0<L**2)
 w=np.zeros(M.vol);w[M.ig]=v;w=w.reshape(M.D)
 norm=np.sum(abs(v))
 print(c,'sizes',len(g),n,'norm l1',norm,'at origin',sum(v),'max',abs(g).max(0),flush=True)
 def mat(w):
  a=np.empty((len(g),len(g)))
  for i in range(0,len(g),64):a[i:i+64]=w.ravel()[idx(g[i:i+64,None]-g,M.D)]
  return a
 V=mat(w)
 # need vv true linear convolution use bigger grid
 D=tuple(ft.next_fast_len(int(i*1.5),real=True) for i in M.D)
 z=np.zeros(np.prod(D));z[idx(M.g,D)]=v
 vv=ft.irfftn(ft.rfftn(z.reshape(D))**2,s=D).ravel()
 delta=box(abs(g).max(0)*2)
 w2=np.zeros(M.vol);w2[idx(delta,M.D)]=vv[idx(delta,D)]
 Y=mat(w2)
 assert R**2>norm+beta
 Y-=V@V; V-=Y/(R**2-norm-beta);del Y
 V[np.diag_indices(len(V))]+=x0-beta
 print("middle",la.eigvalsh(V[n:,n:],subset_by_index=[0,0]))
 a=la.cholesky(V[n:,n:],lower=True)
 d=la.solve_triangular(a,V[n:,:n],lower=True)
 P=V[:n,:n]-d.T@d;P[np.diag_indices(n)]+=x[:n]-x0[:n]
 T=cos(2*pi*g[:n]@t.T)
 if c=='h':T[:,0]=np.sin(2*pi*g[:n]@t[0])
 P+=.5*T@T.T
 res=[]
 for k in corners:
  e=la.eigvalsh(P+np.diag(2*G[:n]@k+k@k),subset_by_index=[0,1])
  res.append(e[0]);print(k,e)
 return P,G[:n]
if __name__=='__main__':gap(sys.argv[1],*map(float,sys.argv[2:]))
