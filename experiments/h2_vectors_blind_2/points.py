from main import data,build,arb,ctx
import random
def check(name,bits):
    ctx.prec=bits
    rng=random.Random(197704)
    R,a,s,d=data(name)
    R=arb(R)
    polys=[list(p.terms()) for p in build(name)]
    def geo(P):
        v=[]
        pot=1/R
        for i in (0,3):
            b,c,z=P[i:i+3]
            A=(b*b+c*c+(z+R/2)**2).sqrt()
            B=(b*b+c*c+(z-R/2)**2).sqrt()
            v.extend([(A+B)/R,(A-B)/R])
            pot-=1/A+1/B
        r=sum((P[j]-P[j+3])**2 for j in range(3)).sqrt()
        v.append(r)
        return v,(-a*(v[0]+v[2])).exp(),pot+s/r
    def wave(P):
        (x,y,X,Y,r),e,_=geo(P)
        return e*sum(c*(x**m*X**n*y**j*Y**k+X**m*x**n*Y**j*y**k)*r**p
                     for m,n,j,k,p,c in d['terms'])/d['denominator']
    for it in range(4):
        raw=[rng.randint(-2500,2500) for _ in range(6)]
        P=[arb(i)/1000 for i in raw]
        v,e,pot=geo(P)
        t=[[w**i for i in range(15)] for w in v]
        def val(poly):
            return sum(c*t[0][i]*t[1][k]*t[2][j]*t[3][h]*t[4][p]
                       for (i,k,j,h,p),c in poly)
        U,S,F,J=map(val,polys)
        x,y,X,Y,r=v
        exact=e*(S+F/(x*x-y*y)+J/(X*X-Y*Y))/r
        u=wave(P)
        assert (u-e*U).contains(0)
        def diff(h):
            lap=0
            for i in range(6):
                for sign in (-1,1):
                    T=P.copy()
                    T[i]+=sign*h
                    lap+=wave(T)-u
            return pot*u-lap/(2*h*h)
        print(name,bits,it,raw,exact.str(19,radius=False),
               *[abs(diff(arb('1e-'+str(j)))-exact).str(4) for j in (5,10,15,20)])
if __name__=='__main__':
    for name in ('4','1.2'):
        for bits in (320,448): check(name,bits)
