from train import *
for c in 'fh':
 P,G=gap(c,8,2.5,.05)
 for m in [3,5,7]:
  pts=sample(c,m)
  vals=[la.eigvalsh(P+np.diag(2*G@k+k@k),subset_by_index=[0,0])[0] for k in pts]
  print('minimum',m,len(vals),min(vals),pts[np.argmin(vals)])
