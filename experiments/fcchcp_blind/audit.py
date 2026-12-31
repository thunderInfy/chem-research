from integ import *
def audit(c):
 M,rho,v,g,G,D=setup(c)
 D=(144,144,144 if c=='f' else 225)
 b=np.load(c+'basis.npy',mmap_mode='r')
 data=np.load(c+'mat.npz');H,R=data['H'],data['R']
 n=M.n
 a=np.zeros(np.prod(D));i=idx(g,D);a[idx(M.g,D)]=v
 f=ft.rfftn(a.reshape(D)).real.copy()
 ds=[];dr=[]
 for d in domain(c):
  for k in cube(c,d,np.array([[.25,.22,.75],[.78,.7,.45],[1,1,1]])):
   L=H[0]+k[0]*H[1]+k[1]*H[2]+k[2]*H[3]
   e,w=la.eigh(L,subset_by_index=[0,n-1]);r=0
   weights=[1]
   for j in range(3):
    weights.append(2*k[j])
    for l in range(j+1):weights.append((2 if l<j else 1)*k[j]*k[l])
   Z=sum(t*y for t,y in zip(weights,R))
   for t,x in zip(e,w.T):
    u=x@b;a.fill(0);a[i]=u
    h=ft.irfftn(ft.rfftn(a.reshape(D))*f,s=D).ravel()
    h[i]+=u*(sq(G)+2*(G@k)-t)
    ds.append(u@h[i])
    dr.append(h@h-x@(Z@x)+t*t)
 print(c,'direct discrepancies',max(abs(np.array(ds))),max(abs(np.array(dr))))
for c in 'fh':audit(c)
