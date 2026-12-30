from calc import *
from scipy.special import roots_laguerre,roots_legendre
def check(c,h,n):
    P=sum(int(round(float(v)*2**55))*p for v,p in zip(c,basis(6,2)))/2**55
    a,b=roots_laguerre(n)
    X=np.repeat(1+a/4,n)[:,None,None]
    R=X+np.tile(a/2,n)[:,None,None]
    Y,e=roots_legendre(n)
    S,f=roots_legendre(n+1)
    dist=(Y[:,None]+1)/2
    Y,S=S*(1-dist)-dist,S*(1-dist)+dist
    D=X*X-Y*Y
    J=R*R-S*S
    W=D*J*(b[:,None]*b).reshape(-1,1,1)*e[:,None]*f*(1-dist)/8
    M=np.stack([(X**i*R**j).ravel() for i in range(9) for j in range(9)])
    N=np.stack([(Y**i*S**j).ravel() for i in range(9) for j in range(9)])
    Z=X*Y
    U=np.sqrt((X**2-1)*(1-Y**2))
    T=np.sqrt((R**2-1)*(1-S**2))
    B=(U-T)**2+(Z-R*S)**2
    C=2*U*T
    def val(q):
        L=np.zeros((3,9,9,9,9))
        for (i,j,k,l,r),a in q.terms(): L[r,i,j,k,l]=float(a.p)/float(a.q)
        return (M.T@L.transpose(0,1,3,2,4).copy().reshape(3,81,81)@N).reshape(3,n*n,n,n+1)
    P1=P.derivative(0)-P
    P2=P.derivative(1)
    def grads(Q):
        return val(Q),val(swap(Q))
    A1,A3=grads(P1)
    A2,A4=grads(P2)
    F=val(P)
    g1,g2=grads((x*x-1)*(P1.derivative(0)-P1)+2*x*P1+(1-y*y)*P2.derivative(1)-2*y*P2)
    G=-.5*(g1/D+g2/J)-h*(1/(X+Y)+1/(X-Y)+1/(R+S)+1/(R-S))*F
    def poly(f,u):return f[0]+u*(f[1]+u*f[2])
    def rhs(v,u):
        dot=Z*R*S+U*T*v
        def mixed(x,y,a,b):
            q=x*x+y*y-1-dot
            z=2*x*y-Z-R*S
            da=(q-z)/(x-y)
            db=(q+z)/(x+y)
            return ((a[1]+2*u*a[2])*(db+da)+(b[1]+2*u*b[2])*(db-da))/2
        cross=mixed(X,Y,A1,A2)+mixed(R,S,A3,A4)
        psi=poly(F,u)
        Hpsi=(poly(G,u)-6*F[2]+(h*psi-2*F[1]-cross)/u)/h**2+psi/(2*h)
        return psi,Hpsi
    sums=np.zeros(5)
    for theta,weight in zip(*roots_legendre(n)):
        v=np.cos(np.pi*(theta+1)/2)
        u=np.sqrt(B+C*(1-v))
        f,g=rhs(v,u)
        z=g+1.17*f
        sums+=[(W*q).sum()*weight/2 for q in [f*f,f*g,u*f*f,u*f*z,u*z*z]]
    m,k,r,s,t0=sums
    E=k/m
    return m,E,h*(t0-2*(E+1.17)*s+(E+1.17)**2*r)/m
if __name__=='__main__':
    d=np.load('g162.npz')
    for i in (1400,1450,1600):
        h=float(Q(i,2000))
        c=optimize((d['G'],d['J']),h)[0]
        for n in [12,16,22]: print(i,n,*check(c,h,n))
