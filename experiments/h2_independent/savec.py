# take ONLY the trial coefficients (rounded to 2^-55) from the given programs
import json
from calc import *
d = np.load('g162.npz')
out = {}
for i in (1375, 1400, 1450, 2400):
    c = optimize((d['G'], d['J']), float(Q(i, 2000)))[0]
    out[str(i)] = [int(round(float(v)*2**55)) for v in c]
json.dump(out, open('coef.json', 'w'))
print('saved', len(c))
