"""Cantera's ignition delay at several tolerances against the interval of a hydrogen certificate. Run check.py on it first.

    uv run python experiments/vign1/compare.py out/h2.json [more certificates]
    uv run python experiments/vign1/compare.py {gri30-c2,gri30,gri30-10atm} DELAY    against a delay in seconds

Each delay is the root of T(t) = T0 + rise by Newton steps, with a new integration from t = 0 for every step."""
import json
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import cantera as ct
from cantera import ck2yaml

sys.path.insert(0, str(Path(__file__).parent))
from scaling import CASES, LEAVE_OUT  # noqa: E402
from search import H2_FILES  # noqa: E402

TOLERANCES = [(1e-9, 1e-15, "default"), (1e-12, 1e-20, "tight"), (1e-14, 1e-24, "tightest")]


def delay(path, problem, rtol, atol, guess):
    target = float(Fraction(problem["t0"]) + Fraction(problem["rise"]))
    t = guess
    for _ in range(5):
        gas = ct.Solution(path) if isinstance(path, str) else path()
        gas.TPX = float(problem["t0"]), float(problem["pressure"]), {n: float(v) for n, v in problem["moles"].items()}
        reactor = ct.IdealGasReactor(gas, clone=False) if ct.__version__ >= "3.2" else ct.IdealGasReactor(gas)
        net = ct.ReactorNet([reactor])
        net.rtol, net.atol, net.max_steps = rtol, atol, 10**6
        net.advance(t)
        g = reactor.phase if hasattr(reactor, "phase") else reactor.thermo
        slope = -(g.partial_molar_int_energies @ g.net_production_rates) / (g.density * g.cv_mass)
        change = (g.T - target) / slope
        t -= change
        if abs(change) < 1e-16 * t:
            break
    return t


def methane(case, reference):
    """The cases of scaling.py. No species has its Tmid above 1478 K (HNCO), in thermo30.dat and in Cantera's own gri30.yaml, and every run
    starts at 1500 K or more, so Cantera uses the same NASA range as we do. AR, which is absent in all cases, has 1000 K in both files. Its two
    ranges have equal coefficients; ck2yaml joins them, and Cantera then reports 5000 K as its Tmid. So the line printed below leaves AR out.
    As in check.kept, a species on both sides (N2 in H + O2 + N2 = HO2 + N2) does not count as taking part."""
    files, t0, pressure, moles, _ = CASES[case]
    rule = LEAVE_OUT.get(case, {})
    with tempfile.TemporaryDirectory() as folder:
        name = str(Path(folder) / "gri30.yaml")
        ck2yaml.convert(*map(str, files), out_name=name, quiet=True, permissive=True)
        whole = ct.Solution(name)

    def small(species):
        atoms = whole.species(species).composition
        return all(atoms.get(element, 0) < count for element, count in rule.items())
    kept = [r for r in whole.reactions() if all(
        small(s) for s in {*r.reactants, *r.products} if r.reactants.get(s, 0) != r.products.get(s, 0))]

    def gas():
        return ct.Solution(thermo="ideal-gas", kinetics="gas", species=whole.species(), reactions=kept)
    print(f"{case}: {len(kept)} reactions, {pressure} Pa, reference {reference:.15e} s; Cantera {ct.__version__}; Tmid at most "
          f"{max(s.thermo.coeffs[0] for s in whole.species() if s.name != 'AR'):g} K")
    problem = dict(t0=t0, rise=400, pressure=pressure, moles=moles)
    for rtol, atol, label in TOLERANCES:
        t = delay(gas, problem, rtol, atol, reference)
        print(f"  {label:9} rtol {rtol:.0e} atol {atol:.0e}: {t:.15e} s, relative distance {(t - reference) / reference:+.1e}", flush=True)


def main():
    if len(sys.argv) == 3 and sys.argv[1] in CASES and sys.argv[1] != "h2":
        return methane(sys.argv[1], float(sys.argv[2]))
    with tempfile.TemporaryDirectory() as folder:
        path = str(Path(folder) / "h2.yaml")
        ck2yaml.convert(*map(str, H2_FILES), out_name=path, quiet=True, permissive=True)
        for name in sys.argv[1:]:
            certificate = json.loads(Path(name).read_text())
            a, b = (float(Fraction(certificate[k], 2**certificate["tick"])) for k in "ab")
            print(f"{name}: [{a:.15e}, {b:.15e}] s, relative width {(b - a) / a:.1e}; Cantera {ct.__version__}")
            for rtol, atol, label in TOLERANCES:
                t = delay(path, certificate["problem"], rtol, atol, a)
                where = "inside" if a <= t <= b else f"outside, relative distance {min(abs(t - a), abs(t - b)) / a:.1e}"
                print(f"  {label:9} rtol {rtol:.0e} atol {atol:.0e}: {t:.15e} s, {where}", flush=True)


if __name__ == "__main__":
    main()
