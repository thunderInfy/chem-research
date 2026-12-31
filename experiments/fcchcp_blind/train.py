from gap import *
def sample(c,m):
 pts=[]
 for d in domain(c):
  if c=='f':
   for i,j,l in it.product(range(m+1),repeat=3):
    if i+j+l<=m:pts.append(np.array([m-i-j-l,i,j,l])@d/m)
  else:
   for i,j,l in it.product(range(m+1),range(m+1),range(m//2+2)):
    if i+j<=m:pts.append(np.array([m-i-j,i,j])@d/m+[0,0,pi/crystal(c)[0][2,2]*l/(m//2+1)])
 return np.unique(np.round(pts,12),axis=0)
def fixed(c,K,D,Q):
 M=model(c,K,D,Q);rho=init(M,c+'3')
 g=shell(M.B,M.A,K);i=idx(g,M.D);G=g@M.B
 M.sub=lambda k:(sq(G+k),i,g)
 return M,M.pot(M.v+M.h*rho),g,G
def initial(M,g,G,k):
 U=cos(2*pi*g@M.t.T).T
 if M.n==2:U[0]=np.sin(2*pi*g@M.t[0])
 return U/(1+sq(G+k))**2
def choose(c,m):
 M,V,g,G=fixed(c,9,24,13)
 pts=sample(c,m);X=[]
 for k in pts:
  u,e,err,j=M.solve(k,V,initial(M,g,G,k),tol=1e-8)
  X.extend(u*(1+sq(G)))
 X=np.array(X)
 sel=[]; res=[]
 for j in range(min(len(pts),160)):
  r=np.sum(X**2,1).reshape(-1,M.n).sum(1)
  p=np.argmax(r);sel.append(p);res.append(sqrt(r[p]))
  if res[-1]<1.e-8:break
  z=la.qr(X[p*M.n:p*M.n+M.n].T,mode='economic')[0]
  for i in range(2):X-=(X@z)@z.T
  X[p*M.n:p*M.n+M.n]=0
 print(c,len(pts),list(enumerate(np.round(np.log10(res[::5]),2))),flush=True)
 np.savez(c+'sel',pts=pts[sel],res=res)
def make(c,num,K=39,D=72,Q=40):
 t0=time.time()
 M,V,g,G=fixed(c,K,D,Q)
 pts=np.load(c+'sel.npz')['pts'][:num]
 U=[]
 for l,k in enumerate(pts):
  u,e,err,j=M.solve(k,V,initial(M,g,G,k),tol=1e-8)
  U.extend(u)
  if l%10==0:print(c,l,k,e,j,time.time()-t0,flush=True)
 np.save(c+'raw',np.array(U))
if __name__=='__main__':
 for c in 'fh':choose(c,7)
