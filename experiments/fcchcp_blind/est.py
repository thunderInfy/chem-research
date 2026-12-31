from he import *
def frozen(c,K,D,Q,m,z,shift,num=0):
 t0=time.time();M=model(c,K,D,Q);rho=init(M,c+'2');V=M.pot(M.v+rho*M.h);band=0;itot=0;ev=[]
 for k,b in grid(c,m,z,shift):
  u,e,err,j=M.solve(k,V,tol=1e-6,num=num)
  band+=b*sum(e[:M.n]);ev.append(e);itot+=j
 E=2*band-.5*np.dot(M.h*rho,rho)
 print(c,K,D,Q,m,z,shift,len(ev),itot,'E %.13f'%E, np.min(ev,0),np.max(ev,0),round(time.time()-t0,2),flush=True)
if __name__=='__main__':
 for c in 'fh':
  for M in (4,6,8,10,12):
   frozen(c,26,48,28,M,0 if c=='f' else round(.63*M),0)
  for K,D,Q in [(20,40,23),(24,48,27),(30,60,34),(35,64,37),(40,72,41)]:
   frozen(c,K,D,Q,4,0 if c=='f' else 3,0)
  frozen(c,22,44,25,4,0 if c=='f' else 2,0,2 if c=='f' else 3)
