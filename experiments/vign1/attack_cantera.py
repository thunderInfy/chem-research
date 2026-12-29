"""f and J of reactor.py against Cantera, at five states of the path of the hydrogen certificate.

    uv run python experiments/vign1/attack_cantera.py

Nothing of the reduction is taken from reactor.py: the concentrations of h2, o2 and h2o come from the elements h and o and from the
internal energy, with Cantera's own u, and the derivatives are differences of Cantera's f. They go upwards in T, and for the trace
radicals along with T: a lower T or more radicals alone need a negative amount of h2o, which Cantera sets to 0 without a word."""
import json
import sys
import tempfile
from pathlib import Path

import cantera as ct
import numpy as np
from cantera import ck2yaml
from flint import arb, arb_poly, ctx

sys.path.insert(0, str(Path(__file__).parent))
from chemcert.source import Source  # noqa: E402
from check import Model, dyadic, reactor_of  # noqa: E402
from reactor import R  # noqa: E402
from search import H2_FILES  # noqa: E402

CERTIFICATE = Path(__file__).parent / "certificates" / "hydrogen-1100K.json"
FORWARD = (-137 / 60, 5, -5, 10 / 3, -5 / 4, 1 / 5)  # first derivative from six points, exact up to degree 5
HEAT = 1e-2  # K
AMOUNT = 1e-10  # mol/cm3; f is a polynomial of low degree in the concentrations, but for the falloff
WARMER = 0.2  # K per step of AMOUNT, which pays for the energy of the radicals


class Cantera:
    """x' for x = (T, c of the free species), in K, mol/cm3 and s."""

    def __init__(self, problem, free, base):
        with tempfile.TemporaryDirectory() as folder:
            path = str(Path(folder) / "mechanism.yaml")
            ck2yaml.convert(*map(str, H2_FILES), out_name=path, quiet=True, permissive=True)
            self.gas = gas = ct.Solution(path)
        self.free, self.base = ([gas.species_index(n) for n in names] for names in (free, base))
        gas.TPX = float(problem["t0"]), float(problem["pressure"]), {n: float(v) for n, v in problem["moles"].items()}
        self.start = gas.concentrations / 1000
        self.energy = gas.partial_molar_int_energies @ self.start
        self.elements = np.array([[gas.n_atoms(n, e) for n in gas.species_names] for e in gas.element_names if e.lower() in ("h", "o")])

    def f(self, x):
        gas = self.gas
        gas.TP = x[0], 1e5
        u, c = gas.partial_molar_int_energies, self.start.copy()
        c[self.base], c[self.free] = 0, x[1:]
        matrix = np.vstack([self.elements[:, self.base], u[self.base]])
        right = np.array([*(self.elements @ (self.start - c)), self.energy - u @ c])
        scale = np.linalg.norm(matrix, axis=1)
        c[self.base] = np.linalg.solve(matrix / scale[:, None], right / scale)
        assert c.min() >= -1e-20, "Cantera would set a negative amount to 0"
        gas.TDX = x[0], c @ gas.molecular_weights * 1000, c / c.sum()
        made = gas.net_production_rates
        return np.array([-(gas.partial_molar_int_energies @ made) / (gas.density * gas.cv_mass), *made[self.free] / 1000])

    def jacobian(self, x):
        columns = []
        for j, v in enumerate(x):
            unit = np.eye(len(x))[j]
            if j == 0 or v < AMOUNT:
                h = AMOUNT if j else HEAT
                step = h * unit + (WARMER * np.eye(len(x))[0] if j else 0)
                along = sum(w * self.f(x + i * step) for i, w in enumerate(FORWARD))
                columns.append((along - WARMER * columns[0] if j else along) / h)
            else:
                h = 1e-3 * v
                wide, near = ((self.f(x + s * unit) - self.f(x - s * unit)) / (2 * s) for s in (h, h / 2))
                columns.append((4 * near - wide) / 3)
        return np.array(columns).T


def compare(fractions=(0.1, 0.32, 0.55, 0.77, 1)):
    """For five pieces: t, T, the largest relative difference of f, and that of J over the largest |J_ij x_j| of its row."""
    certificate = json.loads(CERTIFICATE.read_text())
    model = Model(reactor_of(certificate["problem"], *map(Source.read, H2_FILES)))
    cantera = Cantera(certificate["problem"], model.reactor.free, model.reactor.base)
    pieces, out = certificate["pieces"], []
    for part in fractions:
        k = int(part * (len(pieces) - 1))
        ctx.prec = 160
        x = [arb_poly([dyadic(c, e) for c in row])(arb(0.5)) for row, e in zip(pieces[k]["p"], certificate["e"])]
        f, j = model.at.f(x, True)
        f, j, x = np.array([float(v) for v in f]), np.array([[float(v) for v in row] for row in j]), np.array([float(v) for v in x])
        t = float(sum(p["length"] for p in pieces[:k]) + pieces[k]["length"] / 2) / 2.0**certificate["tick"]
        size = abs(j * x).max(axis=1)[:, None]
        out.append((t, x[0], (abs(f - cantera.f(x)) / abs(f)).max(), (abs(j - cantera.jacobian(x)) * x / size).max()))
    return out


if __name__ == "__main__":
    print(f"Constant volume. R: Cantera {ct.__version__} {ct.gas_constant / 1000!r}, ours {float(R)!r} J/(mol K); both 1 cal = 4.184 J")
    for t, temperature, of_f, of_j in compare():
        print(f"t = {t:.4e} s, T = {temperature:.2f} K: f {of_f:.1e}, J {of_j:.1e}")
