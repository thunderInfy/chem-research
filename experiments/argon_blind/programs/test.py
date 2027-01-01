from core import *
for cut,prev in zip([45,80,125,180],[25,45,80,125]):
    scf(cut,3,'s%d'%cut,'s%d'%prev,2.e-6)
