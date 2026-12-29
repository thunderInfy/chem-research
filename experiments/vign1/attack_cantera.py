"""f and J of reactor.py against Cantera, at five states of the path of a certificate.

    uv run python experiments/vign1/attack_cantera.py                     # the hydrogen certificate
    uv run python experiments/vign1/attack_cantera.py out/gri30.json      # one of certify.py for GRI-Mech 3.0

f is compared twice. "By the balances": nothing of the reduction is taken from reactor.py, the concentrations of the base species (h2,
o2 and h2o for hydrogen) come from the elements and from the internal energy, with Cantera's own u. In doubles that misses an amount by
about 1e-21 mol/cm3. Early on the methane path co2 is 1e-32 mol/cm3, so there this f says nothing about species made from co2 (nco).
"At our amounts": the base species as reactor.py has them, so that only thermo data and rates are compared, and the largest miss of the
balances is printed beside it. The derivatives are differences of Cantera's f, in which the base species change as the balances say. They
go upwards in T, and for the trace radicals along with T: a lower T or more radicals alone need a negative amount of h2o, which Cantera
sets to 0 without a word. What is left of the differences of J moves with HEAT and AMOUNT, so it belongs to the differences."""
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

GRI_FILES = [Path(__file__).parents[2] / "cache" / name for name in ("grimech30.dat", "thermo30.dat")]
CERTIFICATE = Path(__file__).parent / "certificates" / "hydrogen-1100K.json"
FORWARD = (-137 / 60, 5, -5, 10 / 3, -5 / 4, 1 / 5)  # first derivative from six points, exact up to degree 5
HEAT = 1e-2  # K
AMOUNT = 1e-10  # mol/cm3; f is a polynomial of low degree in the concentrations, but for the falloff
WARMER = 0.2  # K per step of AMOUNT, which pays for the energy of the radicals
WARMER_GRI = 0.5  # the same for methane, where CO, whose formation gives heat, has to be paid for with co2: 0.2 K is not enough


class Cantera:
    """x' for x = (T, c of the free species), in K, mol/cm3 and s."""

    def __init__(self, problem, free, base, files=H2_FILES, warmer=WARMER):
        self.warmer = warmer
        with tempfile.TemporaryDirectory() as folder:
            path = str(Path(folder) / "mechanism.yaml")
            ck2yaml.convert(*map(str, files), out_name=path, quiet=True, permissive=True)
            self.gas = gas = ct.Solution(path)
        self.free, self.base = ([gas.species_index(n) for n in names] for names in (free, base))
        gas.TPX = float(problem["t0"]), float(problem["pressure"]), {n: float(v) for n, v in problem["moles"].items()}
        self.start = gas.concentrations / 1000
        self.energy = gas.partial_molar_int_energies @ self.start
        self.elements = np.array([[gas.n_atoms(n, e) for n in gas.species_names] for e in gas.element_names])
        self.elements = self.elements[self.elements[:, self.base].any(axis=1)]  # those that react
        self.known = self.missed = 0  # see at

    def recovered(self, x):
        """All concentrations at x, those of the base species from the balances in doubles."""
        gas = self.gas
        gas.TP = x[0], 1e5
        u, c = gas.partial_molar_int_energies, self.start.copy()
        c[self.base], c[self.free] = 0, x[1:]
        matrix = np.vstack([self.elements[:, self.base], u[self.base]])
        right = np.array([*(self.elements @ (self.start - c)), self.energy - u @ c])
        scale = np.linalg.norm(matrix, axis=1)
        c[self.base] = np.linalg.solve(matrix / scale[:, None], right / scale)
        return c

    def at(self, x, base):
        """From now on the amounts of the base species are `base` at x, and next to x they change as the balances say. Returns by how much
        the balances in doubles miss `base`."""
        self.known, self.missed = np.array(base), self.recovered(x)[self.base]
        return abs(self.known - self.missed).max()

    def amounts(self, x):
        c = self.recovered(x)
        c[self.base] = self.known + (c[self.base] - self.missed)  # in this order: exactly `known` at the x of `at`
        return c

    def f(self, x):
        gas, c = self.gas, self.amounts(x)
        assert c.min() >= -1e-20, "Cantera would set a negative amount to 0"
        gas.TDX = x[0], c @ gas.molecular_weights * 1000, c / c.sum()
        made = gas.net_production_rates
        return np.array([-(gas.partial_molar_int_energies @ made) / (gas.density * gas.cv_mass), *made[self.free] / 1000])

    def turnover(self, x):
        """What f adds up: for each species its creation plus its destruction, for T the sum of |u_k omega_k| in the same units."""
        self.f(x)
        gas = self.gas
        both = gas.creation_rates + gas.destruction_rates
        return np.array([abs(gas.partial_molar_int_energies) @ both / (gas.density * gas.cv_mass), *both[self.free] / 1000])

    def jacobian(self, x):
        columns = []
        for j, v in enumerate(x):
            unit = np.eye(len(x))[j]
            h = 1e-3 * v
            if j == 0 or v < AMOUNT or min(self.amounts(x + s * unit).min() for s in (h, -h)) < 0:
                h = AMOUNT if j else HEAT
                step = h * unit + (self.warmer * np.eye(len(x))[0] if j else 0)
                along = sum(w * self.f(x + i * step) for i, w in enumerate(FORWARD))
                columns.append((along - self.warmer * columns[0] if j else along) / h)
            else:
                wide, near = ((self.f(x + s * unit) - self.f(x - s * unit)) / (2 * s) for s in (h, h / 2))
                columns.append((4 * near - wide) / 3)
        return np.array(columns).T


def states(path=CERTIFICATE, files=H2_FILES, warmer=WARMER, fractions=(0.1, 0.32, 0.55, 0.77, 1)):
    """For the middle of five pieces: t, x, the names of x, the difference of f by the balances relative to f, the largest miss of the
    balances, then at our amounts the difference of f relative to f and to the turnover, and that of J times x_j over the largest
    |J_ij x_j| of its row."""
    certificate = json.loads(Path(path).read_text())
    model = Model(reactor_of(certificate["problem"], *map(Source.read, files)))
    cantera = Cantera(certificate["problem"], model.reactor.free, model.reactor.base, files, warmer)
    pieces = certificate["pieces"]
    for part in fractions:
        k = int(part * (len(pieces) - 1))
        ctx.prec = 160
        x = [arb_poly([dyadic(c, e) for c in row])(arb(0.5)) for row, e in zip(pieces[k]["p"], certificate["e"])]
        f, j = model.at.f(x, True)
        amounts = model.at.amounts(x)[0]
        f, j, x = np.array([float(v) for v in f]), np.array([[float(v) for v in row] for row in j]), np.array([float(v) for v in x])
        t = float(sum(p["length"] for p in pieces[:k]) + pieces[k]["length"] / 2) / 2.0**certificate["tick"]
        size = abs(j * x).max(axis=1)[:, None]
        cantera.known = cantera.missed = 0
        balances = abs(f - cantera.f(x)) / abs(f)
        miss = cantera.at(x, [float(amounts[n]) for n in model.reactor.base])
        off = abs(f - cantera.f(x))
        yield (t, x, model.reactor.variables, balances, miss, off / abs(f), off / cantera.turnover(x),
               abs(j - cantera.jacobian(x)) * abs(x) / size)


def compare():
    """For the hydrogen certificate: t, T, the largest relative difference of f by the balances, and that of J."""
    return [(t, x[0], balances.max(), of_j.max()) for t, x, _, balances, *_, of_j in states()]


if __name__ == "__main__":
    print(f"Constant volume. R: Cantera {ct.__version__} {ct.gas_constant / 1000!r}, ours {float(R)!r} J/(mol K); both 1 cal = 4.184 J")
    for t, x, names, balances, miss, of_f, of_sum, of_j in states(*((sys.argv[1], GRI_FILES, WARMER_GRI) if len(sys.argv) > 1 else ())):
        row, column = np.unravel_index(of_j.argmax(), of_j.shape)
        print(f"t = {t:.4e} s, T = {x[0]:.2f} K: f by the balances {balances.max():.1e} ({names[balances.argmax()]}), they miss {miss:.0e} "
              f"mol/cm3; at our amounts {of_f.max():.1e} ({names[of_f.argmax()]}), over creation + destruction {of_sum.max():.1e} "
              f"({names[of_sum.argmax()]}); J {of_j[row, column]:.1e} ({names[row]} by {names[column]})", flush=True)
