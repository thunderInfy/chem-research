from grow import *
def reference():
    t=time.time()
    pts=np.array([[0.,0.,0.],[.5,.5,.5],[1,0,0],[1,.5,0],[.75,.75,0],[.3,.2,.1],[.625,.375,.25],[.09,.09,0]])
    for cut,start in [(180,'r380'),(225,'r225'),(280,'r380'),(380,'r380'),(500,'r380')]:
        m=model(cut,start,91 if cut==500 else None)
        sol=[];ev=[]
        for k in (pts if cut==380 else pts[:1]):
            op=Op(m,k)
            e,x,it=op.solve(nb=5,tol=1e-9)
            print(cut,k,it,' '.join('%.12f'%z for z in e),round(time.time()-t,1))
            sol.append(x);ev.append(e)
        if cut==380:np.savez('extra',X=np.vstack(sol),z=op.z,ev=ev,K=pts)
def poly(p,order=9):
    from math import factorial
    center=np.array([.55,.27,.14])
    q=(p.op.z+center)*b; q2=square(q)
    h=np.array([v for v in itertools.product(range(order+1),repeat=3) if sum(v)<=order])
    def mp(Z):
        return np.prod([Z[:,j:j+1]**t for j,t in enumerate(h.T)],axis=0)
    coeff=np.array([1/(factorial(i)*factorial(j)*factorial(k)) for i,j,k in h])
    J=mp(q)*coeff
    def mat(r,masks):
        z=(2*np.sqrt(np.pi)*r)**1.5/np.sqrt(W)*np.exp(-.5*r*r*q2)
        return np.hstack([(J.T*z)@(p.X*u).T for u in masks])
    r=.31738081;t=.35161921
    A=mat(r,[1,q2,*q.T]);B=mat(t,[1,*q.T])
    def get(K):
        w=b*(K-center)
        def val(R,C):
            u=mp(-R*R*w)@C
            return (u*np.exp(-.5*R**2*square(w))[:,None]).reshape(len(w),-1,len(p.X))
        g=val(r,A);f=val(t,B)
        s=g[:,0]; v=(3-r*r*square(w))[:,None]*s-r*r*(g[:,1]+2*np.einsum('ijk,ij->ik',g[:,2:],w))
        l=np.sqrt(2)*t*(f[:,1:]+w[:,:,None]*f[:,:1])
        return np.concatenate([s[:,None],(2/np.sqrt(15))*v[:,None],l],axis=1)
    return get
def search():
    t=time.time()
    m=model(380,'r380');op=Op(m,0);d=np.load('extra.npz')
    X=orth(np.vstack([lift(op,'x380')[:86],d['X'][4:30:5]]))
    p=Pod(m,X);A=p.local()+p.T0
    get=poly(p)
    def levels(K):
        return solve(A,p.T,get(K),K,5)[0][:,3:]
    print('setup',time.time()-t)
    print('direct discrepancy',levels(d['K'])-d['ev'][:,3:])
    for n in [8,16,32]:
        K,w=grid(n,typ='c')
        e=levels(K)
        j=np.array([e[:,0].argmax(),e[:,1].argmin()])
        l=np.array([1+e[1:,0].argmax(),1+e[1:,1].argmin()])
        print('mesh',n,len(K),K[j],e[j],K[l],e[l],time.time()-t)
        np.savez('mesh%d'%n,K=K,e=e)
    print('proj diff',np.max(abs(get(K[::120])-p.getP(K[::120]))))
    u=np.array([[1,i/16,j/16] for i in range(17) for j in range(i+1)])
    u/=np.sqrt(square(u))[:,None]
    for r in [.05,.02,.01,.005,.001]:
        y=levels(u*r)-e[0]
        print(r,y[:,0].max(),u[y[:,0].argmax()],y[:,1].min(),u[y[:,1].argmin()])
