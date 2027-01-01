from pod import *
def norm(m,r):return (.5*((m.H*m.mult*r)@r))
def grow(cut,start,src,out,n=10,steps=12,block=24,goal=1e-11,M=None,keep=155):
    t=time.time()
    m=model(cut,start,M);op=Op(m,0)
    K,w=grid(n); u=np.repeat(np.sqrt(2*w),4)
    X=orth(lift(op,src))
    q=b*op.z
    P=projectors(q,K).reshape(-1,len(q))
    Y=np.empty((0,len(q))); denom=np.sqrt(op.T+2)
    print('grow',cut,n,m.M,len(K),len(op.T))
    for i in range(steps+1):
        H=[]
        for s in batches(len(X)-len(Y),6):
            v=X[len(Y):][s];H.append(op.apply(v)-(v@op.P.T)@op.DP)
        Y=np.vstack([Y]+H);del H
        A=Y@X.T
        T=column(2*b*q.T,X)
        p=(P@X.T).reshape(-1,5,len(X))
        e,x=solve(A,T,p,K)
        S=2*w@e.sum(axis=1)-norm(m,m.rho)
        C=x.reshape(-1,len(X))*u[:,None]
        R=C@Y
        U=C@X
        R-=(e-b*b*square(K)[:,None]).reshape(-1,1)*U
        for j in range(3):
            R+=2*b*((C*np.repeat(K[:,j],4)[:,None])@X)*q[:,j]
        L=(x@p.transpose(0,2,1))@D
        for s in batches(len(K),6):
            R.reshape(len(K),4,-1)[s]+= (L[s]@P.reshape(len(K),5,-1)[s])*u.reshape(-1,4,1)[s]
        R/=denom
        d,V=eigh(R@R.T)
        err=d.sum()
        print(i,len(X),'%.12f %.4g %.4g %.2f'%(S,err,d[-1],time.time()-t))
        if err<goal or i==steps:
            dd,Q=eigh(C.T@C)
            good=dd>1.e-16; good[:-keep]=False
            print('kept',good.sum(), 'discard',dd[~good].sum())
            np.savez(out,X=Q[:,good].T[::-1]@X,z=op.z)
            break
        B=V[:,-block:].T@R/denom
        for _ in range(2):B-= (B@X.T)@X
        X=np.vstack((X,orth(B)))
        del U,R
def dosc(cut,start,src,out,n=12,M=None,tol=2e-8,d=120):
    m=model(cut,start,M);op=Op(m,0)
    X=orth(lift(op,src)[:d])
    p=Pod(m,X)
    print('sc',cut,n,len(X),m.M)
    if len(X)*m.M**3<75000000:p.cache()
    p.sc(n,out,tol)
