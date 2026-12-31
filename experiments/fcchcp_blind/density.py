from compress import *
def density(c):
 t0=time.time();M,rho,v,g,G,D=setup(c)
 C=np.load(c+'C.npy');u=np.load(c+'basis.npy',mmap_mode='r')[:len(C)]
 l,z=la.eigh((C+C.T)*.5)
 i=idx(g,D);a=np.zeros(np.prod(D));f=0
 print('eig',l[0],l[-1],'tr',sum(l),flush=True)
 for b,w in zip(l,z.T):
  a.fill(0);a[i]=w@u
  y=ft.rfftn(a.reshape(D))
  f+=2*b*(y.real**2+y.imag**2)
 den=ft.irfftn(f.astype(complex),s=D).ravel()
 small=den[idx(M.g,D)]
 A=crystal(c)[-1]
 ave=np.zeros_like(small);symerr=0
 for s in A:
  sign=1
  if c=='h':
   diff=s@M.t[0]-s[2,2]*M.t[0]
   if np.max(abs(diff-np.rint(diff)))>.1:sign=np.where(M.g[:,2]%2,-1,1)
  j=idx(M.g@s,M.D)
  w=np.zeros(M.vol);w[M.ig]=rho
  symerr=max(symerr,np.max(abs(rho-sign*w[j])))
  ave+=sign*den[idx(M.g@s,D)]/len(A)
 print('sym',symerr,np.max(abs(ave-M.sym(small))))
 lo=np.sum(M.h*(ave-rho)**2)
 # Use actual complement of support
 chk=np.zeros(len(den),bool);chk[idx(M.g,D)]=True;chk[0]=True
 out=np.sum(den[~chk]**2)*8*pi/M.W/1599
 print('rho',den[0],lo,out,'time',time.time()-t0,flush=True)
def extcheck(c):
 M,rho,v=proxy(c)
 g=shell(M.B,M.A,55);x=sq(g@M.B);b=x>40**2+1e-8
 print('tail',c,sum(abs(ext(g[b],x[b],M.t,M.W))))
if __name__=='__main__':
 c=sys.argv[1];extcheck(c);density(c)
