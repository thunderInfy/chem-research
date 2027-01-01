from grow import *
def series(cut,start,src,ns=(8,10,12,14,16),d=160,M=None,out=None):
    t=time.time();m=model(cut,start,M);op=Op(m,0)
    X=orth(lift(op,src)[:d])
    p=Pod(m,X)
    Y=np.empty_like(X)
    for sl in batches(len(X),6):
        u=X[sl];Y[sl]=op.apply(u)-(u@op.P.T)@op.DP
    A=Y@X.T
    print('series',cut,start,src,len(X),m.M,'init',time.time()-t)
    for n in ns:
        K,w=grid(n)
        S=E0=err=var=0; R=np.zeros_like(A);es=[]; xs=[]
        for s in batches(len(K),16):
            Q=projectors(b*op.z,K[s])
            P=(Q.reshape(-1,len(op.T))@X.T).reshape(-1,5,len(X))
            e,x=solve(A,p.T,P,K[s])
            es.extend(e);xs.extend(x)
            S+=2*w[s]@e.sum(axis=1)
            C=x.reshape(-1,len(X))*np.repeat(np.sqrt(2*w[s]),4)[:,None]
            R+=C.T@C
            U=C@X
            rs=C@Y
            for j in range(3):
                rs+=2*b*b*((C*np.repeat(K[s,j],4)[:,None])@X)*op.z[:,j]
            rs-=(e-b*b*square(K[s])[:,None]).reshape(-1,1)*U
            rs=rs.reshape(len(Q),4,-1)
            U=U.reshape(len(Q),4,-1)
            L=U@Q.transpose(0,2,1)
            rs+=(L@D)@Q
            err+=np.einsum('ijk,k,ijk->',rs,1/(op.T+2),rs)
            var+=np.sum(rs**2)
            E0+=np.sum((U**2).sum(axis=1)*np.array([square((op.z+k)*b) for k in K[s]]))+((L@D)*L).sum()
        B=S-norm(m,m.rho)
        print(n,len(K), '%.14f %.3g %.3g %.12f %.2f'%(B,err,var,max(e[3] for e in es),time.time()-t))
    r=p.density(R)
    H=norm(m,r);V=(m.L*m.mult)@r
    E=E0+H+V; delta=norm(m,r-m.rho)
    print('E0 V H S E B delta diff',E0,V,H,S,E,B,delta,E-B-delta)
    if out:np.savez(out,rho=r,keys=m.keys,E=E,B=B,V=V,H=H,E0=E0,S=S,es=es,K=K,w=w,old=m.rho,err=delta**.5,xs=xs)
