from solve import *
def check(tag,bits):
    ctx.prec=bits
    gen=random.Random(7381)
    h,a,U,A,B,C=trial(tag)
    data=json.load(open('h2-depth-R'+tag+'.json'))
    def geo(v):
        Xs=[]; Ys=[]
        V=F(1)/(2*h)
        for i in (0,3):
            t,u,z=v[i:i+3]
            ra=(t*t+u*u+(z+h)**2).sqrt()
            rb=(t*t+u*u+(z-h)**2).sqrt()
            Xs.append((ra+rb)/(2*h))
            Ys.append((ra-rb)/(2*h))
            V-=1/ra+1/rb
        r=sum((v[j]-v[j+3])**2 for j in range(3)).sqrt()
        return Xs+Ys+[r],V+1/r
    def value(v):
        vals,_=geo(v)
        x,X,y,Y,r=[[t**i for i in range(7)] for t in vals]
        u=sum(c*(x[m]*X[n]*y[j]*Y[k]+x[n]*X[m]*y[k]*Y[j])*r[p]
              for m,n,j,k,p,c in data['terms'])
        return u/data['denominator']*(-a*(vals[0]+vals[1])).exp()
    for it in range(4):
        ints=[gen.randint(-150,150) for _ in range(6)]
        v=[F(i)/100 for i in ints]
        vals,V=geo(v)
        t,u,Y,Z,r=vals
        def ev(T):
            return sum(F(c)*t**i*u**j*Y**k*Z**l*r**p
                       for (i,j,k,l,p,_),c in T.terms())
        hu=(ev(A)+ev(B)/(t*t-Y*Y)+ev(C)/(u*u-Z*Z))*(-a*(t+u)).exp()/r
        u0=value(v)
        dif=[]
        for q in (4,8,12):
            step=F(10)**(-q)
            lap=-12*u0
            for i in range(6):
                for s in (-1,1):
                    a1=v.copy()
                    a1[i]+=s*step
                    lap+=value(a1)
            dif.append(abs(V*u0-lap/(2*step**2)-hu).str(5))
        print(tag,bits,ints,hu.str(16),*dif)
if __name__=='__main__':
    for tag in ('1.4','1.425','1.375','1.5'):
        for bits in (192,256):check(tag,bits)
