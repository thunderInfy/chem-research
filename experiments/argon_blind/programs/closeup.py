from grow import *
m=model(380,'r380')
d=np.load('extra.npz')
ref=d['ev'][0,3:5]
for dr in [.01,.001]:
    for u in np.array([[1.,0.,0.],[1.,1.,0.],[1.,1.,1.]]):
        k=dr*u/np.linalg.norm(u)
        e,x,it=Op(m,k).solve(d['X'][:5],nb=5,tol=1.e-10)
        print(dr,u,it,e[3:]-ref)
