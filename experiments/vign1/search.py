"""Makes a certificate for an ignition delay. Untrusted: whatever comes out is judged by check.py.

    uv run python experiments/vign1/search.py out/h2.json [--t0 1100] [--atm 1] [--tolerance 1e-16]

Taylor series of the solution, rounded to dyadic coefficients, then the bounds w: on every subinterval the implicit Euler step of
w' = A w + d, with A and d from the enclosures of the checker. The implicit step grows faster than the equation, as it must."""
import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
from flint import arb, arb_poly, arb_series, ctx  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from chemcert.check import Rejected  # noqa: E402
from check import GUARD, Model, ball, dyadic, reactor_of, sha256, shifted, subinterval  # noqa: E402

CACHE = Path(__file__).resolve().parents[2] / "cache"
H2_FILES = CACHE / "h2_v1b_mech.txt", CACHE / "h2_v1a_therm.txt"
AIR = {"h2": "2", "o2": "1", "n2": "3.76"}
TICK = 100  # times are multiples of 2^-100 s


def problem_of(files, t0, pressure, moles, base, rise="400"):
    return dict(mechanism=sha256(files[0]), thermo=sha256(files[1]), t0=str(t0), pressure=str(pressure), moles=moles,
                base=base, rise=rise)


def hydrogen(t0="1100", atm="1"):
    return problem_of(H2_FILES, t0, Fraction(atm) * 101325, AIR, ["h2", "o2", "h2o"])


def nearest(x):
    """The integer nearest to the middle of a ball."""
    return int((x.mid() + 0.5).floor().mid().unique_fmpz())


def taylor(model, x, degree):
    """Coefficients of the solution through x, one more per evaluation of f."""
    rows = [[v] for v in x]
    for k in range(1, degree + 1):
        ctx.cap = k
        for row, v in zip(rows, model.at.f([arb_series(row) for row in rows])):
            row.append((v[k - 1] / k).mid())
    return rows


def step(rows, tolerance, guess):
    """The step at which the last terms are `tolerance` times the variable (1 K for T), and those sizes."""
    degree = len(rows[0]) - 1
    a = [[float(abs(c)) for c in row] for row in rows]
    h = guess
    for _ in range(30):
        size = [1.0] + [max(c * h**k for k, c in enumerate(row[:4])) for row in a[1:]]
        new = min((tolerance * s / row[k])**(1 / k) for row, s in zip(a, size) for k in (degree - 1, degree) if row[k])
        done = abs(new / h - 1) < 0.01
        h = new
        if done:
            break
    return h, size


def solution(model, target, tolerance, degree, bits, limit=10000):
    """The pieces, up to just after T = target."""
    x, h = [v.mid() for v in model.start], 1e-7
    out = []
    for _ in range(limit):
        rows = taylor(model, x, degree)
        h, size = step(rows, tolerance, h)
        temperature = arb_poly(rows[0])
        final = bool(temperature(arb(h)) > target)
        if final:
            low, high = 0.0, h
            while high - low > 1e-9 * h:
                middle = (low + high) / 2
                low, high = (low, middle) if temperature(arb(middle)) > target else (middle, high)
            h = high + 1e-3 * h
        length = int(h * 2**TICK)
        width = dyadic(length, TICK)
        exponents = [bits - math.frexp(s)[1] for s in size]
        numbers = [[nearest(c * width**k * arb((1, e))) for k, c in enumerate(row)] for row, e in zip(rows, exponents)]
        out.append(dict(length=length, e=exponents, p=numbers))
        x = [arb_poly([dyadic(c, e) for c in row])(arb(1)).mid() for row, e in zip(numbers, exponents)]
        if final:
            return out
    raise Rejected("too many pieces")


def bounds(model, chain, order, growth_step, kelvin_step, box):
    """Adds the bounds w to the pieces; returns the largest w relative to its variable (1 K for T). box: relative half width of
    the box over which J is enclosed; w has to stay inside."""
    last, w = model.start, np.zeros(len(model.start))
    worst = 0.0
    for piece in chain:
        width = dyadic(piece["length"], TICK)
        h = float(width)
        unit = np.array([2.0**-(e + GUARD) for e in piece["e"]])
        polynomials = [arb_poly([dyadic(c, e) for c in row]) for row, e in zip(piece["p"], piece["e"])]
        end = [p(arb(1)) for p in polynomials]
        w = w + [float(abs(p(arb(0)) - x).upper()) for p, x in zip(polynomials, last)]
        size = np.array([1.0] + [max(abs(float(p(arb(0)))), abs(float(v))) for p, v in zip(polynomials[1:], end[1:])])
        jacobian = np.array([[float(v) for v in row] for row in model.at.f([v.mid() for v in end], True)[1]])
        rate = np.linalg.eigvals(jacobian * size[None, :] / size[:, None]).real.max()
        parts = max(1, h * rate / growth_step, abs(float(end[0] - last[0])) / kelvin_step)
        parts = 2**math.ceil(math.log2(parts))
        rows = []
        for j in range(parts):
            middle, half = subinterval(j, parts)
            local = shifted(polynomials, middle)
            values = model.values(local, half)
            a = np.array([[float(v) for v in row] for row in model.growth(values, [arb(box * s) for s in size])])
            d = np.array([float(v) for v in model.defect(polynomials, local, middle, half, width, order)])
            a = (a + 1e-9 * abs(a)) * size[None, :] / size[:, None]
            left, right = euler(a, d / size * (1 + 1e-6) + 1e-60, w / size * (1 + 1e-12), h / parts)
            worst = max(worst, left.max(), right.max())
            if worst > box:
                raise Rejected(f"the bounds leave the box at T = {float(values[0].mid()):.2f}, relative w {worst:.2e}")
            rows.append([[math.ceil(v) + 1 for v in side * size / unit] for side in (left, right)])
            w = np.array(rows[-1][1], dtype=float) * unit
        piece["w"] = rows
        last = end
    return worst


def euler(a, d, left, h):
    """w at both ends of a step with slope > a w + d at both. The slope is the one asked for at the right end, or a larger number
    `given` where the left end asks for more. A fast variable that is asked to jump gets a larger left end instead."""
    left = np.maximum(left, h * d)
    n = len(a)
    fast = -h * np.diag(a) > 1
    stiff = np.maximum(-h * np.diag(a), 1)
    fixed, given = np.zeros(n, bool), np.zeros(n)
    for _ in range(200):
        right = np.linalg.solve(np.eye(n) - h * np.where(fixed[:, None], 0, a), left + h * np.where(fixed, given, d))
        ask_left, ask_right = (a @ w + d + 1e-9 * (abs(a) @ w) for w in (left, right))
        slope = (right - left) / h
        jump = fast & (ask_left > slope)
        low = np.where(fixed, np.maximum(ask_left, ask_right) > slope, ~fast & (ask_left > slope))
        if not jump.any() and not low.any():
            return left, right * (1 + 1e-12)
        given = np.where(low, np.maximum(ask_left, ask_right) + 1e-9 * (abs(a) @ right), given)
        fixed |= low
        left = np.where(jump, left * (1 + 1e-6) + (ask_left - slope) * h * (1 + stiff) / stiff**2, left)
    raise Rejected("no bound found on a subinterval")


def interval(chain, target):
    """[a, b] from the last piece, with w_T of its last subintervals."""
    piece = chain[-1]
    p = arb_poly([dyadic(c, piece["e"][0]) for c in piece["p"][0]])
    slope = p.derivative()
    s = arb(1)
    for _ in range(12):
        s = (s - (p(s) - target) / slope(s)).mid()
    w = max(side[0] for pair in piece["w"][-2:] for side in pair) / 2**(piece["e"][0] + GUARD)
    margin = int(1.01 * w / float(slope(s)) * piece["length"]) + 2
    middle = sum(p["length"] for p in chain[:-1]) + nearest(s * piece["length"])
    return middle - margin, middle + margin


def search(problem, mechanism, thermo, tolerance=1e-16, degree=24, bits=90, order=12, growth_step=0.05, kelvin_step=2.0,
           box=1e-4):
    clock = [time.perf_counter()]
    model = Model(reactor_of(problem, mechanism, thermo))
    target = ball(Fraction(problem["t0"]) + Fraction(problem["rise"]))
    chain = solution(model, target, tolerance, degree, bits)
    clock.append(time.perf_counter())
    relative = bounds(model, chain, order, growth_step, kelvin_step, box)
    a, b = interval(chain, target)
    clock.append(time.perf_counter())
    print(f"{len(chain)} pieces, {sum(len(p['w']) for p in chain)} subintervals; largest relative w {relative:.2e}; delay "
          f"{b / 2**TICK:.12e} s, relative width {(b - a) / b:.2e}; solution {clock[1] - clock[0]:.1f} s, bounds "
          f"{clock[2] - clock[1]:.1f} s", flush=True)
    return dict(problem=problem, tick=TICK, order=order, a=a, b=b, pieces=chain)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("out")
    parser.add_argument("--t0", default="1100")
    parser.add_argument("--atm", default="1")
    parser.add_argument("--tolerance", type=float, default=1e-16)
    parser.add_argument("--degree", type=int, default=24)
    parser.add_argument("--bits", type=int, default=90)
    parser.add_argument("--order", type=int, default=12)
    parser.add_argument("--growth-step", type=float, default=0.05)
    parser.add_argument("--kelvin-step", type=float, default=2.0)
    parser.add_argument("--box", type=float, default=1e-4)
    args = parser.parse_args()
    certificate = search(hydrogen(args.t0, args.atm), *H2_FILES, args.tolerance, args.degree, args.bits, args.order,
                         args.growth_step, args.kelvin_step, args.box)
    Path(args.out).parent.mkdir(exist_ok=True)
    Path(args.out).write_text(json.dumps(certificate))


if __name__ == "__main__":
    main()
