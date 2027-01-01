from evals import *
def cutoff():
    for cut in [125,180,225,280,330,380]:
        series(cut,'r380','x380',(10,),120)
    grow(500,'r380','x380','x500',10,3,14,3.e-13,90+1,164)
def verify(cut=380):
    m=model(cut,'r380');K,w=grid(16)
    op=Op(m,0); X=orth(lift(op,'x380'))
    d=np.load('f380.npz'); print('verify')
    for i in [0,1,26,67,112,148]:
        k=K[i]
        op=Op(m,k)
        U=d['xs'][i]@X
        e0=eigh(op.apply(U)@U.T,eigvals_only=True)
        e,x,it=op.solve(U,tol=2.e-9)
        print(i,k,it,e,max(e0-e),2*sum(e0-e))
