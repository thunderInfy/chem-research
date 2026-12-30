from calc import A,Q,np,zero
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
def blocks(b,h,par,n,sqrt):
    d=[4*b*i+(i+1-2*h/b)*(2*i+1)-i+b*b+2*b-4*h for i in range(n)]
    off=[-(i+1)*(i+1-2*h/b) for i in range(n)]
    def c(j): return (j+1)/sqrt((2*j+1)*(2*j+3))
    l=range(par,2*n,2)
    e=[j*(j+1)-b*b*(c(j-1)**2+c(j)**2) if j else -b*b*c(0)**2 for j in l]
    r=[-b*b*c(j)*c(j+1) for j in l]
    return (d,off),(e,r)
def lowest(B):
    return eigh_tridiagonal(B[0],B[1][:-1],eigvals_only=True,
                            select='i',select_range=(0,0))[0]
def action(B,v):
    d,c=B
    return [d[i]*x+(c[i-1]*v[i-1] if i else 0)+c[i]*z for i,(x,z) in
            enumerate(zip(v,v[1:]+[zero]))]+[c[-1]*v[-1]]
def dot(v,w):return sum(x*y for x,y in zip(v,w))
def state(B,f):
    d,c=B
    v=[A(1)]+[zero]*(len(d)-1)
    for _ in range(2):
        a=[x-A(float(f))-A('1e-7') for x in d]
        for j in range(1,len(v)):
            q=c[j-1]/a[j-1]
            a[j]-=q*c[j-1]
            v[j]-=q*v[j-1]
        for j in reversed(range(len(v))):
            v[j]=(v[j]-(c[j]*v[j+1] if j+1<len(v) else zero))/a[j]
        r=dot(v,v).sqrt()
        v=[x/r for x in v]
    e=dot(v,action(B,v))
    t=action(B,v)
    for i,x in enumerate(v): t[i]-=e*x
    return v,e,dot(t,t)
def ion(R,par,n=80,extra=False):
    h=A(R)/2
    def vals(b):return list(map(lowest,blocks(b,float(h),par,n,np.sqrt)))
    b=brentq(lambda b:sum(vals(b)),float(h)*0.4,float(h)*2.5,xtol=1.e-14)
    f,g=vals(b)
    b=A(float(b))
    B,C=blocks(b,h,par,n,lambda x:A(x).sqrt())
    v,e,t=state(B,f)
    w,r,s=state(C,g)
    Y2=(sum((2*i+par)*(2*i+par+1)*x*x for i,x in enumerate(w))-r)/(b*b)
    Xv=action(([1+(2*i+1)/(2*b) for i in range(n)],
               [-(i+1)/(2*b) for i in range(n)]),v)
    D=dot(Xv,Xv)-Y2
    assert D>0 and b>0
    E=((e+r)/D-b*b)/(2*h*h)
    assert E < -A(1)/2
    delta=A(1)/(n+1)
    M=(2*n+2)**2*b/delta+9*(n+1)*(2*n+2)**2*delta*(1+(1+b/delta).log())
    var=M*(t+s+(e+r)**2)/(D*4*h**4)
    if extra:
        X2v=action(([1+(2*i+1)/(2*b) for i in range(n+1)],
                   [-(i+1)/(2*b) for i in range(n+1)]),Xv)
        Y2w=[((2*i+par)*(2*i+par+1)*x-y)/(b*b) for i,(x,y) in enumerate(zip(w+[zero],action(C,w)))]
        rms=h*(2*((dot(X2v,X2v)-dot(Y2w,Y2w))/D-1)).sqrt()
        return E-var/(-A(1)/2-E),E,rms
    return E-var/(-A(1)/2-E),E
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        for j in range(2):
            lo,hi=ion(Q(arg),j)
            print(arg,j,lo.str(20),hi.str(20),(hi-lo).str(5))
