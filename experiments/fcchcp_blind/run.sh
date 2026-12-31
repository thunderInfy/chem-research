export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/work/pkgs
set -e
python3 he.py f 15 36 17 4 0 0 f0 - 1e-7
python3 he.py h 15 36 17 4 2 0 h0 - 1e-7
python3 he.py b 15 36 17 4 2 0 b0 - 1e-7
python3 he.py f 24 48 27 6 0 0 f1 f0 1e-6
python3 he.py h 24 48 27 6 4 0 h1 h0 1e-6
python3 he.py f 30 60 34 8 0 0 f2 f1 5e-7
python3 he.py h 30 60 34 8 5 0 h2 h1 5e-7
python3 he.py f 38 72 40 6 0 0 f3 f2 5e-7
python3 he.py h 38 72 40 6 4 0 h3 h2 5e-7
python3 est.py
python3 separate.py
for c in f h; do
z=0
if test "$c" = h; then z=5; fi
python3 he.py "$c" 30 60 34 8 "$z" 0 "${c}fine" "${c}2" 2.e-8
done
python3 - <<'PY'
from est import *
for c in 'fh':
 for m,z in [(8,5),(10,6)]:
  frozen(c,34,64,37,m,0 if c=='f' else z,0)
PY
python3 checks.py
python3 checkgap.py
python3 train.py
python3 -c "from train import *;make('f',66);make('h',64)"
python3 compress.py f
python3 integ.py f 10 8 6
python3 compress.py h
python3 integ.py h 10 8 7
for c in f h; do
if test $c = f; then r=46; else r=92; fi
python3 integ.py $c 12 10 9 $r
python3 integ.py $c 12 10 9
python3 integ.py $c 16 12 10
python3 density.py $c
done
python3 audit.py
