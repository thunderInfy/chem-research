from solve import *
def pivots(h,par,N,K,e,lam,lower=False):
    p=h*(-2*e).sqrt()
    c=2*h/p
    # x coordinate, add lam
    val=None
    assert N>c+1 and K>=2
    for n in reversed(range(N)):
        diag=2*p*(2*n+1)+(2*n+1)*(F(n)+Q(1,2)-c)+Q(1,2)+p*p-4*h+lam
        if val is None:
            val=diag-(N*(N-c) if lower else 0)
        else:
            val=diag-((n+1)*(n+1-c))**2/val
        if n: assert val>0
    rad=val
    val=None
    # y coordinate, subtract lam
    def d(j):
        return F(Q(j*j,4*j*j-1))
    for i in reversed(range(K)):
        j=2*i+par
        diag=j*(j+1)-p*p*(d(j)+d(j+1))-lam
        if val is None:
            val=diag-(p*p if lower else 0)
        else:
            val=diag-p**4*d(j+1)*d(j+2)/val
        if i: assert val>0
    return rad,val

def root(h,par,N,K,bits=256,lower=False):
    ctx.prec=bits
    e,lam=(F('-.65'),F('1.6')) if par else (F('-1.28'),F('-.44'))
    step=F(2)**(-bits//3)
    for i in range(12):
        f,g=pivots(h,par,N,K,e,lam,lower)
        if max(abs(f),abs(g)) < F(2)**(-bits//2):
            return e,lam
        a,c=pivots(h,par,N,K,e+step,lam,lower)
        b,d=pivots(h,par,N,K,e,lam+step,lower)
        a,b,c,d=(a-f)/step,(b-f)/step,(c-g)/step,(d-g)/step
        det=a*d-b*c
        e=(e+(b*g-d*f)/det).mid()
        lam=(lam+(c*f-a*g)/det).mid()
    raise ValueError('precision')
if __name__=='__main__':
    for tag in ['1.375','1.4','1.425','1.5']:
        h=trial(tag)[0]
        for par in (0,1):
            for N,K,bits,lo in [(12,5,160,False),(28,8,192,False),(56,12,256,False),(100,18,320,False),(100,18,320,True)]:
                e,lam=root(h,par,N,K,bits,lo)
                print(tag,par,N,K,bits,lo,e.str(42),lam.str(12))

def ion(h,par):
    e,lam=root(h,par,100,18,320)
    eps=F("1e-25")
    assert 0<h<1 and abs(lam)<3
    for sign in [-1,1]:
        test=e+sign*eps
        p=h*(-2*test).sqrt()
        assert Q(1,2)<p<2
        r,s=pivots(h,par,100,18,test,lam+sign*2*h*h*eps,sign<0)
        assert sign*r<0 and sign*s<0
    assert e+eps < Q(-1,2)
    return e+F(0,"1e-25")
