from math import exp,sqrt,log,pi
import csv
R=8.31446261815324
N=6.02214076e23
def coll(t,diameter,epsilon,reduced_grams_per_mol):
    mean_speed_cm=100*sqrt(8*R*t*1000/(pi*reduced_grams_per_mol))
    area=pi*(diameter*1e-8)**2
    u=epsilon/t
    omega=1.16145*u**.14874+.52487/exp(.7732/u)+2.16178/exp(2.43787/u)
    return mean_speed_cm*area*N*omega
def ninth(t):
    # DLR 185 and 245. Form 2*vinyl-butadiene from the low coefficient sets.
    a=2*3.36377642-4.10599669
    b=2*2.65765722e-4-5.05575563e-3
    c=2*2.79620704e-5-5.83885454e-5
    d=-2*3.72986942e-8+8.05950198e-8
    e=2*1.51590176e-11-3.27447711e-11
    f=2*34474.9589-11509.2468
    g=2*7.91510092-8.42978067
    ln_kp=a*(log(t)-1)+b*t/2+c*t*t/6+d*t**3/12+e*t**4/20-f/t+g
    ln_reverse=log(4.03e19)-log(t)-411000/(R*t)-ln_kp+log(R*t*1e6/101325)
    limit=coll(t,4.100,209.,(2*12.011+3*1.008)/2)/2
    return exp(ln_reverse),limit
def thirtieth(t):
    # n-heptane line 765. Pure N2 has unit efficiency.
    n2=100/(R*1e6/101325*t)
    lowM=3.75e33*exp(-4.8*log(t)-1900*4.184/(R*t))*n2
    lnfc=log(.354*exp(-t/132)+.646*exp(-t/1315)+exp(-5566/t))
    offset=log(lowM/1e17)-.4*log(10)-.67*lnfc
    width=.75*log(10)-1.27*lnfc-.14*offset
    F=exp(lnfc*width**2/(width**2+offset**2))
    k=F/(1/lowM+1e-17)
    limit=coll(t,(3.721+2.05)/2,sqrt(265.3*145),25.03*1.008/26.038)
    return k,limit
table=list(csv.reader(open('recompute.csv')))
for i,calc in ((9,ninth),(30,thirtieth)):
    vals=[]
    for t in (500,1000):
        k,l=calc(t)
        print(i,t,k,l,k/l)
        vals.extend(format(x,'.5e') for x in (k,l,k/l))
    assert vals==table[i][1:7],(vals,table[i])
print('Both manual checks passed at both temperatures')
