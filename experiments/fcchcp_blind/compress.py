from train import *
def layout(c):
 return (135,135,135 if c=='f' else 216)
def setup(c):
 M,rho,v=proxy(c)
 g=shell(M.B,M.A,39);G=g@M.B
 D=layout(c)
 assert np.all(np.array(D)>2*79*la.norm(M.A,axis=1)/(2*pi))
 return M,rho,v,g,G,D
def compress(c):
 t0=time.time()
 M,rho,v,g,G,D=setup(c)
 u=la.qr(np.load(c+'raw.npy').T,mode='economic',overwrite_a=True)[0].T.copy()
 print(c,u.shape,D,'QR',time.time()-t0,flush=True)
 np.save(c+'basis',u)
 a=np.zeros(np.prod(D));a[idx(M.g,D)]=v
 pot=ft.rfftn(a.reshape(D)).real.copy()
 i=idx(g,D);h=np.empty_like(u); y=np.empty_like(u)
 for j,b in enumerate(u):
  a.fill(0);a[i]=b
  w=ft.rfftn(a.reshape(D));w*=pot
  h[j]=ft.irfftn(w,s=D).ravel()[i]
  w*=pot
  y[j]=ft.irfftn(w,s=D,overwrite_x=True).ravel()[i]
  if j%20==0:print(j,time.time()-t0,flush=True)
 Z=y@u.T-h@h.T
 print('tail square eig',la.eigvalsh(Z)[[0,-1]],flush=True)
 del y
 h+=sq(G)*u
 H=[h@u.T]+[(u*x)@u.T for x in 2*G.T]+[u@u.T]
 Z+=h@h.T
 R=[Z]
 for j,x in enumerate(2*G.T):
  d=u*x
  R.append(d@h.T)
  for l in range(j+1):R.append((d*(2*G[:,l]))@u.T)
 def sym(a):return .5*(np.array(a)+np.transpose(a,(0,2,1)))
 print('done',time.time()-t0,flush=True)
 np.savez(c+'mat',H=sym(H),R=sym(R))
if __name__=='__main__':compress(sys.argv[1])
