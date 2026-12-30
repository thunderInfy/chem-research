import csv,re,functools
rows=list(csv.DictReader(open('recompute_rows.csv')))
@functools.lru_cache(None)
def lines(f): return open(f,encoding='latin1').read().split('\n')
def clean(s): return s.partition('!')[0].strip()
if __name__=='__main__':
 for f in dict.fromkeys(r[k] for r in rows for k in ['reactions','thermo','transport']):
  print(f,[(i+1,clean(s)[:85]) for i,s in enumerate(lines(f)) if re.match(r'(?i)^\s*(?:reac\w*|ther\w*|tran\w*|end)(\s|$)',clean(s))][:20])
 for r in rows:
  l=lines(r['reactions']); ix=int(r['line'])-1
  print(r['id'],l[ix].strip())
  for s in l[ix+1:ix+40]:
   if '=' in clean(s):break
   if clean(s): print('   ',clean(s))
