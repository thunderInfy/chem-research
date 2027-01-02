"""How fast do the plane-wave coefficients of rho and of the exchange potential fall, and how much of the residual is exchange? Floats, no proof.

    nice -n 19 uv run experiments/lda_certificate/fields.py NAME M ECUT K [K ...]

rho is the converged density of residual.py. Shells of 3/bohr: the l2 norm of the coefficients. Then, for the lowest states U of H[rho] on
|G| <= K at one k-point, ||(1 - P_K) V U||^2 for V = the exchange potential alone and for V = all the rest.
"""
import json
import os
import sys

import residual as r
import numpy as np

name, m, ecut = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
os.nice(max(0, 19 - os.nice(0)))
Q, study, out = 36.0, r.study, {}
small = study.crystal(name, ecut, m)


class Part(study.Crystal):
    """The same crystal with one part of the potential: `part` = all, exchange or rest."""
    part = "all"

    @property
    def W(self):
        exchange = -self.coefficients(4 / 3 * study.CX * self.rho_real() ** (1 / 3))
        whole = super().W
        return {"all": whole, "exchange": exchange, "rest": whole - exchange}[self.part]


c = r.larger(small, name, 750.0)
g = np.sqrt(c.G2)
third = c.coefficients(4 / 3 * study.CX * c.rho_real() ** (1 / 3))
shells = range(6, 48, 3)
for label, f in (("rho", c.rho / c.omega), ("exchange potential", third)):
    out[label] = {a: float(f"{np.sqrt((f[(g > a) & (g <= a + 3)] ** 2).sum()):.2g}") for a in shells}
    print(label, out[label], flush=True)
rho, cuts = c.rho_real(), {}
for q in (16, 20, 24, 30, 36, 42, 48):                                         # w = the exchange potential cut at |G| <= q
    w = c.real_space(np.where(g <= q, third, 0)).real
    d = w - 4 / 3 * study.CX * rho ** (1 / 3)
    cuts[q] = {"half int rho W^2, Ry2": float(0.5 * (rho * d**2).mean() * c.omega), "sup |W|, Ry": float(abs(d).max()), "min w / max w": float(w.min() / w.max())}
    print(q, cuts[q], flush=True)
out["exchange potential cut at q"] = cuts
out["rho min at (share of the cell)"] = [float(i / n) for i, n in zip(np.unravel_index(rho.argmin(), rho.shape), rho.shape)]
out["rho at the origin"] = float(rho[0, 0, 0])
print(out["rho min at (share of the cell)"], out["rho at the origin"], flush=True)
for K in map(float, sys.argv[4:]):
    c = r.larger(small, name, max((K + Q) ** 2, 4 * K * K) / 4 + 1)
    c.__class__ = Part
    k = np.array([0.25, 0.25, 0.25]) @ c.B
    s = study.fl.Sphere(c, K, Q)
    U = s.solve(k, c.N, tol=1e-6)[1][:, : c.N]
    row = {"all": float(s.outside(k, U))}
    channels = c.channels
    for c.part in ("exchange", "rest"):
        c.channels = channels if c.part == "rest" else ()
        row[c.part] = float(study.fl.Sphere(c, K, Q).outside(k, U))
    out[f"outside |G| <= {K:g}, Ry2"] = row
    print(K, row, flush=True)
path = r.HERE / "results.json"
table = json.loads(path.read_text())
table[f"fields {name} {ecut:g}"] = out
path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
