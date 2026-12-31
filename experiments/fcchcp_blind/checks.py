from he import *
def simple(c):
 A,B,t,W,S=crystal(c);n=len(t);a=sqrt(.8);b=sqrt(.2)
 g=np.array([[1,0,0]]); x=sq(g@B)
 p=np.arange(n)[:,None]*np.array([[0,0,1]])
 T=2*(a*a*sum(sq(p@B))+b*b*sum(sq((p+g)@B))+n*sum(sq(B))/12)
 V=2*(2*n*a*b)*ext(g,x,t,W)[0]
 J=8*pi/W*(2*n*a*b)**2/x[0]
 print('analytic',c,T,V,J,T+V+J)
 for L in [12,20]:
  D=(L,)*3;grid=np.indices(D).reshape(3,-1).T/L
  freq=np.rint(np.array(np.meshgrid(*[np.fft.fftfreq(L)*L]*3,indexing='ij')).reshape(3,-1).T).astype(int)
  f=2j*pi*grid; y=np.exp(f@p.T);z=np.exp(f@(p+g).T)
  den=2*abs(a*y+b*z)**2@np.ones(n)/W
  q=sq(freq@B);q[0]=1
  v=ext(freq,q,t,W);v[0]=0
  pot=ft.ifftn(v.reshape(D)).real.ravel()*L**3
  rh=ft.fftn(den.reshape(D)).ravel()/L**3;rh[0]=0
  ph=ft.ifftn((8*pi*rh/q).reshape(D)).real.ravel()*L**3
  kin=0
  for k in np.array(list(it.product([-1,1],repeat=3)))/sqrt(12):
   grad=a*y[:,:,None]*((p+k)@B)+b*z[:,:,None]*((p+k+g)@B)
   kin+=2*np.sum(abs(grad)**2)/L**3/8
  w=W*np.mean(den*pot);j=.5*W*np.mean(ph*den)
  print('fft',L,kin,w,j,kin+w+j)
def fold(m,z,K,D,Q):
 # b lattice = P times f lattice
 P=np.array([[-1,1,0],[0,-1,1],[1,1,1]])
 M=model('f',K,D,Q);N=model('b',K,D,Q)
 assert np.max(abs((P@M.A)@(P@M.A).T-N.A@N.A.T))<1.e-10
 F=init(M,'f2');H=np.zeros(N.vol);H[idx(M.g@P.T,N.D)]=3*F
 H=H[N.ig];wf=M.pot(M.v+M.h*F);wb=N.pot(N.v+N.h*H)
 ef=eb=0;emax=0;inverse=np.linalg.inv(P.T)
 for k,w in grid('b',m,z):
  b=N.solve(k,wb,tol=5e-7)[1]
  ff=[]
  for j in [-1,0,1]:
   a=(k+np.array([0,0,j]))@inverse;a-=np.rint(a)
   ff.append(M.solve(a,wf,tol=5e-7)[1][0])
  emax=max(emax,np.max(abs(b-np.sort(ff))))
  ef+=w*sum(ff);eb+=w*sum(b)
 print('fold',m,z,K,D,Q,emax,(2*ef-1.5*(F*M.h)@F)/3,(2*eb-.5*(H*N.h)@H)/3,flush=True)
if __name__=='__main__':
 for c in 'fh':simple(c)
 for c in 'fhb':
  for u in [.4,.55,.7]:
   print(c,u,[float(ion(c,M,u)) for M in [6,10,14,18]])
 fold(4,2,20,48,24)
 fold(6,3,24,48,27)
