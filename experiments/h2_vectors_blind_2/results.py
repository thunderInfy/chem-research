from decimal import Decimal as D,getcontext
from main import data,rs
getcontext().prec=90
def cv(q): return D(int(q.numerator))/int(q.denominator)
def read(fn,i):
    rows={r:[] for r in rs}
    for line in open(fn):
        q=line.split()
        if 'coeff' not in q: rows[q[0]].append(tuple(map(D,q[i:q.index('bits') if 'bits' in q else len(q)])))
    return rows
vals=read('values',4)
eig=read('levels',6)
def report(rows):
    for i in range(len(rows['4'])-1):
        deltas=[[abs(x-y) for x,y in zip(row[i],row[i+1])] for row in rows.values()]
        print(i,*[('%.3g'%max(z)) for z in zip(*deltas)])
def derived(name,i=-1,j=-1):
    R,_,s,_=data(name)
    inv=1/cv(R)
    s=cv(s)
    n,e,tau=vals[name][i]
    g,o=eig[name][j]
    e0=2*g+inv
    z=g-D('0.5')-2*o
    rho=inv+min(g-D('0.5'),2*o)
    a=e-e0
    v=rho-e0
    assert 0<a<v
    L=e0+a*a*(v-a)/(a*(v-a)+v*tau/s)
    return (n,e,tau,g,o,L),(e0,rho,a,v,v-a,z)
if __name__=='__main__':
    report(vals)
    report(eig)
    for name in rs:
        row,detail=derived(name)
        print(name, data(name)[2],*[f'{t:.17g}' for t in row])
        print(name,*[f'{t:.12f}' for t in detail])

    for i,j in [(0,0),(1,1),(4,4),(5,5)]:
        print(i,j,'max L change vs final',max(abs(derived(name,i,j)[0][-1]-
                 derived(name)[0][-1]) for name in rs))
