from core import *
def simple(n):
    A=np.ones((3,3))-2*np.eye(3); z=np.vstack([np.zeros(3),-A[0],A])
    X=np.eye(5)[1:]; X[0,:2]=2**(-.5)
    E1=E2=0
    u,w=np.polynomial.legendre.leggauss(n)
    U=np.array(list(itertools.product(u*.5,repeat=3)))
    K=U@A; weights=np.prod(np.array(list(itertools.product(w*.5,repeat=3))),axis=1)
    m=Model(6);M=m.M
    c=np.zeros((4,M**3));c[:,m.index(z.astype(int))]=X
    F=rfftn(c.reshape(4,M,M,M),axes=(1,2,3))
    r=irfftn(2*(abs(F)**2).sum(axis=0),s=(M,M,M)).ravel()[m.gi]
    v=m.L[m.ix]@r+.5*m.H[m.ix]@(r*r)
    for k,wi in zip(K,weights):
        q=(z+k)*b; P=proj(q,square(q))
        E1+=2*wi*np.trace(X@(np.diag(square(q))+P.T@D@P)@X.T)
        for p in [(P[:,0]+P[:,1])/np.sqrt(2),*P.T[2:]]:
            E2+=2*wi*(p[:2]@h@p[:2]+D[2,2]*np.dot(p[2:],p[2:]))
    s=3*b*b
    print(n,E1+v,E2+2*(4*.75*b*b+3.5*s)+2*loc(s)+8*np.pi/W/s, v,E2)
for n in [4,6,8,10]:simple(n)
