from ion import *
def run(tag,full):
    h,a,U,A,B,C=trial(tag)
    b=2*a
    assert b>2
    rows=[reduce(t,h,b,i==5) for i,t in enumerate(products(U,A,B,C))]
    for row in rows:
        assert max(p.degree() for p in row)<=36
        assert sum(abs(q) for p in row for q in p.coeffs())<10**17
    pars=[(352,40,200,6)]
    if full:
        pars=[(192,12,100,5),(256,18,150,5),(320,24,200,6)]+pars
    for cfg in pars:
        N,E,tau=quad(rows,h,b,*cfg)
        print(tag,cfg,N,E,tau)
    potential.cache_clear()
    R=2*h
    g,o=[ion(h,i) for i in range(2)]
    e0=2*g+1/R
    assert g-Q(1,2)<2*o
    rho=g-Q(1,2)+1/R
    alpha=E-e0
    v=rho-e0
    assert 0<alpha<v
    L=e0+alpha**2*(v-alpha)/(alpha*(v-alpha)+v*tau)
    for name,val in zip('N E tau g o L e0 rho alpha v gap'.split(),
                        (N,E,tau,g,o,L,e0,rho,alpha,v,v-alpha)):
        print(tag,name,val.str(30))
    return R,L
if __name__=='__main__':
    vals=[run(tag,'quick' not in sys.argv) for tag in ('1.375','1.4','1.425','1.5')]
    for (x,f),(y,g) in zip(vals,vals[1:]):
        a=(g*y*y-f*x*x)/(y-x)
        b=f*x*x-a*x
        t=-2*b/a
        assert a<0 and b>0
        if t<x: t=F(x)
        elif t>y: t=F(y)
        else: assert x<t<y
        print(x,y,'slope,intercept,Rmin,min',a,b,t,(a*t+b)/t**2)
