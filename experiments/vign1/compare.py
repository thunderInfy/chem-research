"""Cantera's ignition delay at several tolerances against the interval of a hydrogen certificate. Run check.py on it first.

    uv run python experiments/vign1/compare.py out/h2.json [more certificates]

Each delay is the root of T(t) = T0 + rise by Newton steps, with a new integration from t = 0 for every step."""
import json
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import cantera as ct
from cantera import ck2yaml

sys.path.insert(0, str(Path(__file__).parent))
from search import H2_FILES  # noqa: E402

TOLERANCES = [(1e-9, 1e-15, "default"), (1e-12, 1e-20, "tight"), (1e-14, 1e-24, "tightest")]


def delay(path, problem, rtol, atol, guess):
    target = float(Fraction(problem["t0"]) + Fraction(problem["rise"]))
    t = guess
    for _ in range(5):
        gas = ct.Solution(path)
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


def main():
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
