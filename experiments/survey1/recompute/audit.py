from inspect_rows import *
from collections import defaultdict
def split_eq(s):
 s=re.sub(r'\(\+M\)','',s)
 def expand(name):
  if name.startswith("2C2H4"): return ['C2H4']*2
  return [name]
 return tuple(tuple(sorted(a for p in side.split('+') for a in expand(p))) for side in re.split(r'<=>|=>|=',s))
def eq(r):return split_eq(r['equation in the file'])
def rx(s):
 ss=clean(s).rsplit(None,3)
 if len(ss)==4 and '=' in ss[0]:
  return ''.join(ss[0].split()),ss[1:]
if __name__=='__main__':
 for f in dict.fromkeys(r['reactions'] for r in rows):
  rr=[r for r in rows if r['reactions']==f]; names=set(); pair=set()
  idx=defaultdict(list)
  for i,s in enumerate(lines(f)):
   a=rx(s)
   if a:idx[tuple(sorted(split_eq(a[0].upper())))].append((i+1,a[0]))
  for r in rr:
   assert rx(lines(f)[int(r['line'])-1])[0]==r['equation in the file']
   matches=idx[tuple(sorted(split_eq(r['equation in the file'].upper())))]
   if len(matches)>1:print('same reaction',r['id'],matches)
   names.update(sum(eq(r),())); pair.update(eq(r)[r['f/r']=='r'])
  for k,need in [('thermo',names),('transport',pair)]:
   d=defaultdict(list)
   file=rr[0][k]
   for i,s in enumerate(lines(file)):
    if not clean(s):continue
    n=clean(s).split()[0]
    if f==file and not ((k=='thermo' and 50<i<336) or (k=='transport' and 337<i<408)):continue
    if n.upper() in {x.upper() for x in need}: d[n.upper()].append((i+1,s.rstrip()))
   print(file,'missing',need-{x for x in need if x.upper() in d})
   for x,v in d.items():
    if k=='thermo' or v[0][1].split()[0] not in need or len(v)>1:
     for i,s in v:
      print(i,s[:81])
      if k=='thermo':
       for line,count in zip(lines(file)[i:i+3],[5,5,4]):
        if not all(re.fullmatch(r'\s*[+-]?\d\.\d{8}[Ee][+-]\d\d',line[j*15:j*15+15]) for j in range(count)): print('  check',repr(line))
