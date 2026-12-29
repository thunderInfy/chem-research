"""Attack on check_frame.py: the committed hydrogen certificate for problems that differ a little from its own.

    uv run python experiments/vign1/attack_neighbours.py [part/parts]

part/parts: only every parts-th problem, from number part on, so that two runs can share the work.

Each problem has another rate constant, start or rise, and the certificate is given the right hashes for it. Path, frame and interval stay.

The checker splits a part while the bound of the defect is above a goal. A change of the problem does not get smaller by splitting, so each
part would be split 2^4 times in vain (about 20 CPU minutes per problem). Here a part is split where the unchanged problem needs it. The
bounds are as valid as the checker's own, and above them by less than that goal. The first case, no change, has to pass. The delay then moves by an
amount that we estimate with Cantera (finite differences, a few digits). If it moves out of [a, b], the claim is false and must be
rejected; if it stays well inside, the claim is true and may pass. About 2 CPU minutes per problem that is not rejected early."""
import copy
import json
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

import cantera as ct
import numpy as np
from cantera import ck2yaml

sys.path.insert(0, str(Path(__file__).parent))
import check_frame  # noqa: E402
from chemcert.source import Source  # noqa: E402
from check import Model, reactor_of, shifted, subinterval  # noqa: E402
from check_frame import Rejected, check  # noqa: E402
from search import H2_FILES  # noqa: E402

CERTIFICATE = Path(__file__).parent / "certificates" / "hydrogen-1100K.json"
LINE, OTHER = "h+o2 = o+oh    1.915E+14", "h2o2+h = h2o+oh   2.410E+13"
CASES = [("rise", "0")] + [("A of h+o2=o+oh", d) for d in ("1e-3", "1e-15", "1e-21", "1.5e-22", "2e-23")] + [
    ("A of h2o2+h=h2o+oh", "1e-15"), ("T0", "1e-19"), ("pressure", "1e-20"), ("n2", "1e-19"), ("rise", "1e-19"), ("rise", "-1e-19"),
    ("rise", "1e-22")]  # relative changes


def text(x):
    """A decimal text for a Fraction whose denominator divides a power of 10."""
    k = next(k for k in range(80) if (x * 10**k).denominator == 1)
    return f"{(x * 10**k).numerator}E-{k:02d}" if k else str(x.numerator)


def files_and_problem(problem, what, change, folder):
    """The mechanism file and the problem with one number multiplied by 1 + change."""
    mechanism, problem, factor = H2_FILES[0], copy.deepcopy(problem), 1 + Fraction(change)
    if what.startswith("A of"):
        old = LINE if "o2=o" in what else OTHER
        head, number = old.rsplit(maxsplit=1)
        source = mechanism.read_text(encoding="latin-1")
        assert source.count(old) == 1
        mechanism = folder / f"{abs(hash((what, change)))}.txt"
        mechanism.write_text(source.replace(old, f"{head} {text(Fraction(number) * factor)}"), encoding="latin-1")
        problem["mechanism"] = Source.read(mechanism).sha256
    elif what == "n2":
        problem["moles"]["n2"] = text(Fraction(problem["moles"]["n2"]) * factor)
    else:
        key = {"T0": "t0"}.get(what, what)
        problem[key] = text(Fraction(problem[key]) * factor)
    return mechanism, problem


def delay(mechanism, problem, folder):
    path = folder / "mechanism.yaml"
    ck2yaml.convert(str(mechanism), str(H2_FILES[1]), out_name=str(path), quiet=True, permissive=True)
    gas = ct.Solution(str(path))
    t0, target = float(Fraction(problem["t0"])), float(Fraction(problem["t0"]) + Fraction(problem["rise"]))
    gas.TPX = t0, float(Fraction(problem["pressure"])), {n: float(Fraction(v)) for n, v in problem["moles"].items()}
    reactor = ct.IdealGasReactor(gas, clone=False)
    net = ct.ReactorNet([reactor])
    net.rtol, net.atol = 1e-11, 1e-22
    while reactor.T < target:
        before = net.time, reactor.T
        net.step()
    slope = -float(gas.partial_molar_int_energies @ gas.net_production_rates) / (gas.density * gas.cv_mass)
    h, over = net.time - before[0], reactor.T - target
    bend = (before[1] - reactor.T + slope * h) / h**2  # T(end - s) = T_end - slope s + bend s^2, through both ends of the step
    s = over / slope
    for _ in range(50):
        s = (over + bend * s * s) / slope
    return net.time - s


def split_as_for(plain):
    """check_frame.defect, but the decision to split is taken with the bound for the unchanged problem."""
    def defect(model, chain, piece, j, parts, unit, depth=check_frame.SPLITS):
        polynomials, width = chain.polynomials[piece], chain.time_width(piece)
        middle, half = subinterval(j, parts)
        moved = shifted(polynomials, middle)
        goal = plain.defect(polynomials, moved, middle, half, width, chain.order)
        if depth and any(float(v * width) > chain.aim * u for v, u in zip(goal, unit)):
            return np.maximum(*(defect(model, chain, piece, i, 2 * parts, unit, depth - 1) for i in (2 * j, 2 * j + 1)))
        return np.array([check_frame.up(v / s) for v, s in zip(model.defect(polynomials, moved, middle, half, width, chain.order), chain.size)])
    return defect


def main():
    part, parts = map(int, (sys.argv[1] if len(sys.argv) > 1 else "0/1").split("/"))
    certificate = json.loads(CERTIFICATE.read_text())
    problem, half = certificate["problem"], Fraction(certificate["b"] - certificate["a"], 2 * 2**certificate["tick"])
    check_frame.defect = split_as_for(Model(reactor_of(problem, *map(Source.read, H2_FILES))))
    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        plain = delay(H2_FILES[0], problem, folder)
        print(f"delay with Cantera {plain:.6e} s; half width of [a, b] {float(half):.2e} s", flush=True)
        slopes = {}
        for what in {w for w, _ in CASES[part::parts]}:
            up, down = (delay(*files_and_problem(problem, what, d, folder), folder) for d in ("1e-3", "-1e-3"))
            slopes[what] = (up - down) / 2e-3
            print(f"  d(delay)/d ln({what}) = {slopes[what]:.3e} s", flush=True)
        for what, change in CASES[part::parts]:
            begin = time.perf_counter()
            mechanism, changed = files_and_problem(problem, what, change, folder)
            moved = slopes[what] * float(change) / float(half)
            try:
                check({**certificate, "problem": changed}, Source.read(mechanism), Source.read(H2_FILES[1]))
                result = "VERIFIED"
            except Rejected as error:
                result = f"rejected, {error}"
            wrong = "  <-- A FALSE CLAIM PASSED" if result == "VERIFIED" and abs(moved) > 1.1 else ""
            print(f"{what} * (1 + {change}): the delay moves by {moved:+.2g} half widths: {result} "
                  f"({time.perf_counter() - begin:.0f} s){wrong}", flush=True)


if __name__ == "__main__":
    main()
