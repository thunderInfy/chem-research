from core import *
from scipy.integrate import quad
from scipy.special import erf,gamma,spherical_jn
def fourier():
    for q in [0.,b*np.sqrt(3),2*b,3.,6.,10.,14.]:
        def I(f):
            return quad(f,0,6,epsabs=1.e-14,epsrel=1.e-13,limit=200)[0]
        if q:
            c=-4*np.pi*8/q**2+4*np.pi*I(lambda r:8*r*(1-erf(r/(.4*np.sqrt(2))))*spherical_jn(0,r*q))
            g=4*np.pi*I(lambda r:-7.1*r*r*np.exp(-r*r/.32)*spherical_jn(0,r*q))
            v=2/W*np.array([c,g])
            ref=2/W*np.exp(-.08*q*q)*np.array([-32*np.pi/q**2,-7.1*(2*np.pi)**1.5*.4**3])
            print('loc',q,v, v-ref, sum(v)-loc(q*q))
        vals=[]
        for l,i,r0 in [(0,1,.31738081),(0,2,.31738081),(1,1,.35161921)]:
            u=l+(4*i-1)/2
            def R(r):return np.sqrt(2)*r**(l+2*(i-1))*np.exp(-.5*(r/r0)**2)/r0**u/np.sqrt(gamma(u))
            vals.append(np.sqrt(4*np.pi*(2*l+1)/W)*I(lambda r:r*r*R(r)*spherical_jn(l,q*r)))
            assert abs(I(lambda r:r*r*R(r)**2)-1)<2.e-13
        print('proj',q,np.array(vals),vals-proj(np.array([[0,0,q]]),np.array([q*q]))[[0,1,4],0])
def symmetry(full):
    cut=12; n=4;m=Model(cut);K,w=grid(n,full)
    ops=[Op(m,k) for k in K]
    R=m.z
    mult=np.ones(len(R)) if full else m.mult
    r=np.where(square(R)==0,8.,0.) if full else m.rho
    L=m.L[m.ix] if full else m.L; H=m.H[m.ix] if full else m.H
    arr=[]; M=m.M
    for op in ops:
        u=op.z;g=m.index(u[:,None,:]-u[None,:,:])
        arr.append((g,np.diag(op.T)+op.P.T@op.DP))
    for j in range(45):
        v=np.zeros(M**3);v[m.gi]=L+H*r if full else (L+H*r)[m.ix]
        s=0; d=np.zeros_like(v);emax=-np.inf;emin=np.inf
        for wi,(g,A) in zip(w,arr):
            e,x=eigh(A+v[g],subset_by_index=[0,4])
            s+=2*wi*e[:4].sum()
            emax=max(emax,e[3]);emin=min(emin,e[4])
            d+=np.bincount(g.ravel(),(2*wi*(x[:,:4]@x[:,:4].T)).ravel(),minlength=len(v))
        y=d[m.gi] if full else np.bincount(m.ix,d[m.gi])/mult
        f=y-r
        err=np.sqrt(.5*((H*mult*f)@f))
        if err<1e-9:break
        r=r+.45*f
    print('sym',full,len(K),j,err,s-.5*((H*mult*r)@r)+err**2,emax,emin)
if __name__=='__main__':fourier();symmetry(False);symmetry(True)
