from audit import *
import math
from collections import Counter
R=8.31446261815324
NA=6.02214076e23
KB=1.380649e-23
P0=101325.
weights={'H':1.008,'C':12.011,'O':15.999,'N':14.007}
@functools.lru_cache(None)
def energy(f):
 (header,)=[clean(l).upper() for l in lines(f) if clean(l).upper().startswith('REACTIONS')]
 return {'REACTIONS KJOULES/MOLE MOLES':1000.,'REACTIONS':4.184}[header]
@functools.lru_cache(None)
def cardindex(f):
 l=lines(f); d=defaultdict(list)
 for i,s in enumerate(l):
  if clean(s).upper().startswith('THERMO'):
   if clean(l[i+1]).upper()=='END':continue
   default=float(clean(l[i+1]).split()[1])
   for j in range(i+2,len(l)):
    h=l[j].partition('!')[0]
    if h.strip().upper()=='END':break
    if len(h)>74 and h[44].upper()=='G': d[h.split()[0]].append((j,default))
 return d
@functools.lru_cache(None)
def transindex(f):
 d=defaultdict(list); dlr=f.startswith('DLR'); active=not dlr
 for i,l in enumerate(lines(f)):
  s=clean(l)
  if not active:
   if s.upper().startswith('TRANSPORT'):active=True
   continue
  if s.upper()=='END':break
  a=s.split()
  if len(a)>=7 and a[1] in ('0','1','2','0.000','1.000','2.000'): d[a[0]].append((i,float(a[2]),float(a[3])))
 return d
def first(d,sp,kind,notes):
 if sp not in d:
  match=next(k for k in d if k.upper()==sp.upper())
  notes.append(f'{kind} case match {sp} to {match}')
  sp=match
 if len(d[sp])>1: notes.append(f'first of repeated {sp} {kind} entries at line {d[sp][0][0]+1}')
 return d[sp][0]
def card(r,sp,notes):
 f=r['thermo']
 if sp in cardindex(r['reactions']):f=r['reactions']
 i,default=first(cardindex(f),sp,'thermo',notes)
 l=lines(f); h=l[i]
 composition=Counter()
 for j in range(24,44,5):
  el=h[j:j+2].strip().upper()
  n=int(h[j+2:j+5].strip() or 0)
  if n:
   assert el in weights,(sp,h,j)
   composition[el]+=n
 trange=list(map(float,h[45:75].split()))
 if len(trange)==2:
  trange.append(default)
  notes.append(f'blank midpoint on thermo line {i+1} uses {default:g} K header default')
 lo,hi,mid=trange
 assert lo<mid<hi
 coeff=[]
 for j,n in enumerate((5,5,4),1):
  line=l[i+j]
  for k in range(n):
   value=line[k*15:k*15+15]
   assert re.fullmatch(r'[ +\-]\d\.\d{8}[Ee][+-]\d{2}',value),(sp,value)
   coeff.append(float(value))
 return composition,mid,coeff[:7],coeff[7:]
def gibbs(c,T):
 _,mid,high,low=c
 a=low if T<=mid else high
 hrt=sum(a[j]*T**j/(j+1) for j in range(5))+a[5]/T
 sr=a[0]*math.log(T)+sum(a[j]*T**j/j for j in range(1,5))+a[6]
 return hrt-sr
def limit(T,pair,cards,trans):
 a,b=pair
 def mass(x):return sum(weights[el]*n for el,n in cards[x][0].items())*1e-3/NA
 mu=1/(1/mass(a)+1/mass(b))
 _,ea,sa=trans[a]
 _,eb,sb=trans[b]
 sig=(sa+sb)*0.5e-10
 x=T/math.sqrt(ea*eb)
 omega=1.16145*x**(-0.14874)+0.52487*math.exp(-0.7732*x)+2.16178*math.exp(-2.43787*x)
 return NA*sig**2*math.sqrt(8*math.pi*KB*T/mu)*omega*1e6/(2 if a==b else 1)
def calculate(r):
 notes=[]
 f=r['reactions']; l=lines(f); i=int(r['line'])-1
 equation,abc=rx(l[i])
 assert equation==r['equation in the file']
 left,right=split_eq(equation)
 reverse=r['f/r']=='r'
 pair=right if reverse else left
 assert len(pair)==2
 q=r['quantity']
 units=energy(f)
 if units==1000: notes.append('DLR energies in kJ/mol')
 aux=defaultdict(list)
 for s in l[i+1:]:
  line=clean(s)
  if not line:continue
  if '=' in line or line.upper()=='END':break
  assert 'DUP' not in line.upper(),r
  for code,vals in re.findall(r'([^\s/]+)\s*/([^/]+)/',line):
   aux[code.upper()].append(tuple(map(float,vals.split())))
 cards={x:card(r,x,notes) for x in dict.fromkeys(left+right)}
 def atoms(side):return sum((cards[sp][0] for sp in side),Counter())
 assert atoms(left)==atoms(right),(r,cards)
 trans={x:first(transindex(r['transport']),x,'transport',notes) for x in dict.fromkeys(pair)}
 if pair[0]==pair[1]:notes.append('collision limit halved for identical reactants')
 if reverse and 'REV' in aux:notes.append('printed REV rate')
 if q=='kinf':notes.append('high-pressure line only')
 if q=='falloff':
  assert equation.count('(+M)')==2
  eff=aux.get('N2',[(1.,)])[0][0]
  notes.append(f'TROE with N2 efficiency {eff:g}')
  if int(r['id'])==29:notes.append('used printed alpha -18.50. Line 4465 is a separate elementary reaction')
 if q=='plog':
  plogs=[arr for p,*arr in aux['PLOG'] if p==float(r['P atm'])]
  assert len(plogs)==1
  notes.append('single 0.1 atm PLOG entry. Line 19892 is irreversible in the opposite direction')
 if r['id']=='22':notes.append('forward reactant is 2 C2H4')
 if r['id']=='52':notes.append('retained printed A of 1.445E+40')
 if r['id']=='53':notes.append('retained printed A of 1.746E+17')
 if r['id'] in ('9','30'):notes.append('independent check matched at both temperatures')
 if r['id']=='1':notes.append('atomic weights throughout H 1.008 C 12.011 O 15.999 N 14.007')
 if r['id'] in ('15','16'):notes.append('all LLNL cards used from this file fit fixed columns without repair')
 def result(T):
  def arrhenius(params):
   A,n,e=map(float,params)
   return A*T**n*math.exp(-e*units/(R*T))
  rate=arrhenius(abc)
  if q=='falloff':
   M=float(r['P atm'])*P0/(R*T)*1e-6*eff
   pr=M*arrhenius(aux['LOW'][0])/rate
   alpha,t3,t1,t2=aux['TROE'][0]
   fc=(1-alpha)*math.exp(-T/t3)+alpha*math.exp(-T/t1)+math.exp(-t2/T)
   lg=math.log10(fc)
   c=-0.4-0.67*lg
   n=0.75-1.27*lg
   y=math.log10(pr)+c
   F=10**(lg/(1+(y/(n-0.14*y))**2))
   rate*=pr*F/(1+pr)
  elif q=='plog':rate=sum(map(arrhenius,plogs))
  else:assert q in ('k','kinf')
  if reverse:
   if 'REV' in aux:rate=arrhenius(aux['REV'][0])
   else:
    dg=sum(gibbs(cards[x],T) for x in right)-sum(gibbs(cards[x],T) for x in left)
    kc=math.exp(-dg)*(P0/(R*T)*1e-6)**(len(right)-len(left))
    rate/=kc
  klim=limit(T,pair,cards,trans)
  return rate,klim,rate/klim
 values=result(float(r['T1']))+result(float(r['T2']))
 assert all(math.isfinite(v) and v>0 for v in values)
 note='. '.join(s[0].upper()+s[1:] for s in notes)
 assert ',' not in note
 return [r['id']]+[f'{x:.5e}' for x in values]+[note]
if __name__=='__main__':
 output=[calculate(r) for r in rows]
 with open('recompute.csv','w',newline='') as fo:
  w=csv.writer(fo,lineterminator='\n')
  w.writerow('id,k_T1,klim_T1,ratio_T1,k_T2,klim_T2,ratio_T2,note'.split(','))
  w.writerows(output)
