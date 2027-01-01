#!/bin/sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=/work/pkgs
python3 -u -c "from core import scf; scf(25,3,'s25')"
python3 -u test.py
python3 -u tails.py
python3 -u -c "from pod import sample; sample(100,6,'s180','x100')"
python3 -u -c "from pod import trial; trial()"
python3 -u -c "from grow import grow; grow(225,'r100','x100','x225',10,13,24,1e-12)"
python3 -u -c "from grow import dosc; dosc(225,'r100','x225','r225',12,d=135)"
python3 -u -c "from grow import grow; grow(380,'r225','x225','x380',10,7,20,2e-12,75,162)"
python3 -u -c "from evals import series; series(380,'r225','x380',(4,6,8,10,12,14,16),162,out='f380')"
python3 -u -c "from grow import dosc; dosc(380,'f380','x380','r380',16,tol=5e-11,d=160)"
python3 -u -c "from confirm import cutoff; cutoff()"
python3 -u -c "from confirm import verify; verify()"
python3 -u checks.py
python3 -u simple.py
python3 -u -c "from levels import reference; reference()"
python3 -u -c "from levels import search; search()"
python3 -u closeup.py
python3 -u -c "from count import check; check()"
python3 -u -c "from count import count; count(16,40)"
python3 -u bound.py
python3 -u refine.py
