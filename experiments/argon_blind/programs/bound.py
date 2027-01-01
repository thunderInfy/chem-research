from count import *
def curvature(q,T,X,P):
    s=.31738081; t=.35161921
    r2=np.array([s,s,t,t,t])[:,None]**2
    l=(r2**2*T-3*r2)*P
    l[1]+=s*s*(2/np.sqrt(15))*(4*s*s*T-6)*P[0]
    l[2:]-=2*t*t*P[2:]
    c=np.sum(((X@P.T)@D)*(X@l.T))
    for j in range(3):
        dp=-r2*P*q[:,j]
        dp[1]-=(4*s*s/np.sqrt(15))*q[:,j]*P[0]
        dp[2+j]+=np.sqrt(2)*t*(2*np.sqrt(np.pi)*t)**1.5/np.sqrt(W)*np.exp(-.5*t*t*T)
        u=X@dp.T;c+=((u@D)*u).sum()
    return c
def bound():
    t=time.time(); m=model(380,'r380')
    op=Op(m,0); X=orth(lift(op,'x380'))
    data=np.load('f380.npz'); K,w=data['K'],data['w']
    M=81
    ind=lambda z:(z%M)@np.array([M**2,M,1])
    v=np.zeros(M**3)
    v[ind(m.z)]=np.where(m.q2[m.ix]<=400,m.V[m.ix],0)
    F=rfftn(v.reshape((M,)*3)).real
    allz=bcc(40/b+1.2)
    ii=ind(op.z);beta=0;theta=-1;R=0;S=0;gamma=0
    for i,k in enumerate(K):
        U=data['xs'][i]@X
        q=(op.z+k)*b;T=square(q);P=proj(q,T)
        beta+=2*w[i]*curvature(q,T,U,P)
        # full residual in integer FFT storage
        Z=np.zeros((4,M**3));Z[:,ii]=U
        y=rfftn(Z.reshape((4,M,M,M)),axes=(1,2,3))
        y*=F
        Y=irfftn(y,s=(M,)*3,axes=(1,2,3),overwrite_x=True).reshape(4,M**3)
        Y[:,ii]+=T*U
        q1=(allz+k)*b;t1=square(q1); j=(t1<=1600)
        Y[:,ind(allz[j])]+=((U@P.T)@D)@proj(q1[j],t1[j])
        A=Y[:,ii]@U.T
        S+=2*w[i]*np.trace(A)
        theta=max(theta,np.linalg.eigvalsh(A)[-1])
        Y[:,ii]-=A@U
        R+=2*w[i]*np.sum(Y**2)
        gamma=max(gamma,np.linalg.norm(U@U.T-np.eye(4)))
        if i%30==0:print(i,time.time()-t,theta,R)
    B=S-norm(m,np.where(m.q2<=400,m.rho,0))
    j2=2*(1.5**5/20-3*(.5**5/20+.5**4/12+.5**3/6))
    mu=b*b/16**2
    lo=B-R/(.6-theta)
    up=data['E']+j2*mu*(8+beta/3)
    print('theta S B R gram',theta,S,B,R,gamma)
    print('sampled lo up',lo,data['E'])
    print('beta j2 mu up2 err4',beta,j2,mu,up,8*.52*1.25*j2*mu**2)
    print('continuum',lo-8*6.32*mu-8.e-10,up+8*.52*1.25*j2*mu**2)
if __name__=='__main__':bound()
