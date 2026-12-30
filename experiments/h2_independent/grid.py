from calc import *
from ion import ion
from far import far
def fixed(x,sign=1,n=12):
    return Q(int((sign*x*10**n).floor().unique_fmpz())*sign,10**n)
def mo(R,F,b,bases,data):
    h=R/2
    c,_,_=optimize(data,float(h))
    norm,E,tau=certify(F,b,bases,c,h)
    g,G=ion(R,0)
    o,O=ion(R,1)
    e0=2*g+1/A(R)
    v=(g-A(1)/2).min(2*o)-2*g
    a=E-e0
    assert 0<a<v
    L=e0+a*a*(v-a)/(a*(v-a)+v*tau)
    print(float(R),'g,o',g.str(18),G.str(18),o.str(18),O.str(18))
    print('result',*(x.str(17) for x in (norm,E,tau,L,E-L)))
    return fixed(L),fixed(E,-1)
def chord(x,y):
    r,l=x
    s,h=y
    m=(s*s*h-r*r*l)/(s-r)
    b=r*r*l-m*r
    if not (m<0 and b>0): return min((l,r),(h,s))
    z=max(r,min(s,-2*b/m))
    return (m*z+b)/(z*z),z
base=[500,750,1000,1150,1250,1300,1350,1375,1400,1450,1600,1800,2150,2400]
extra=[1490,1418]
def build(nums):
    b=Q(1)
    F=moments(A(2*b))
    bases=list(basis(6,2))
    d=np.load('g162.npz')
    data=d['G'],d['J']
    for i in nums:
        R=Q(i,1000)
        L,H=mo(R,F,b,bases,data)
        print('node',i,L,H)
def rest():
    for i in [2800,3500,4250,5250,6500,8000,11000,16000,25000,40000]:
        R=Q(i,1000)
        L=far(R)[0] if i<8000 else 2*ion(R,0)[0]+1/A(R)
        print('node',i,fixed(L),0)
def report(files):
    dic={350:(Q(-8,7),Q(0))}
    for f in files:
        for line in open(f):
            if line.startswith('node '):
                _,i,L,H=line.split()
                dic[int(i)]=(Q(L),Q(H))
    for k in range(3):
        grid=sorted([350]+base+extra[:k]+[2800,3500,4250,5250,6500,8000,11000,16000,25000,40000])
        pts=[(Q(i,1000),dic[i][0]) for i in grid]
        ls=[]
        for x1,x2 in zip(pts,pts[1:]):
            v,z=chord(x1,x2)
            ls.append(v)
            print(*(A(x).str(14) for x in [x1[0],x1[1],x2[0],z,v]))
        L=min(ls)
        H=min(dic[i][1] for i in base+extra[:k])
        print('depth',*(A(x).str(17) for x in [-1-H,-1-L,H-L,min(l for r,l in pts)-L]))
if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='rest':rest()
    elif arg=='report':report(sys.argv[2:])
    else:build((base+extra)[int(arg):int(arg)+8])
