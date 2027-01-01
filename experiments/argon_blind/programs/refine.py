from evals import *
def inside():
    m=model(380,'r380')
    m.V[m.q2>400]=0
    v=np.zeros(m.M**3);v[m.gi]=m.V[m.ix]
    m.fx=rfftn(v.reshape((m.M,)*3)).real.copy()
    op=Op(m,0); X=orth(lift(op,'x380'))
    data=np.load('f380.npz'); K,w=data['K'],data['w']
    Y=np.empty_like(X)
    for sl in batches(len(X),6):
        u=X[sl];Y[sl]=op.apply(u)-(u@op.P.T)@op.DP
    R=S=0; amin=1
    for i,k in enumerate(K):
        x=data['xs'][i]
        U=x@X
        q=(op.z+k)*b;T=square(q);P=proj(q,T)
        y=x@Y+U*(T-op.T)+((U@P.T)@D)@P
        A=y@U.T
        S+=2*w[i]*np.trace(A)
        amin=min(amin,np.linalg.eigvalsh(A)[0])
        R+=2*w[i]*np.sum((y-A@U)**2)
    print('inside',R,S,amin)
    rr=1.770e-8
    cost=1.2*rr/352+(np.sqrt(R)+57*np.sqrt(rr)/352)**2/.089
    print('cost',cost)
def response():
    series(380,'r380','x380',(18,),160,out='d18')
    m=model(380,'d18');op=Op(m,0)
    e,x,it=op.solve(nb=5,tol=1.e-10)
    print('Gamma',it,e[3],e[4])
if __name__=='__main__':inside();response()
