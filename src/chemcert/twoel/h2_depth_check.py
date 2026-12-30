"""Proves lower <= D_e <= upper for the well depth of H2: D_e = -1 - inf E0(R) over all R > 0, E0(R) the ground-state energy with fixed
nuclei at the distance R, 1/R included (bohr, hartree). It is not D_0 and not a measured number. From the same bounds it proves an
interval that contains every R at which E0 is lowest (notes/h2-bond-length.md), if the bounds outside the list are good enough for it.

    uv run python -m chemcert.twoel.h2_depth_check src/chemcert/twoel/certificates/h2-depth.json [PROCESSES]

Trusted: this file, h2_check.py, h2plus_check.py and he_check.py. Not trusted: the list, the certificates and what made them. The list
holds distances and names of certificates, and no energy: every bound is computed here from its certificate. The steps P1 to P8 are
proven in notes/h2-well-depth.md.
A name is looked up in the folder of the list. Only the name is checked: if it is a symbolic link, the link is followed, also out of
the folder. Each name is opened once, so all that the report says of a name comes from the same bytes.

List: {"format": "h2-depth-1", "helium": file, "upper": file, "left": R, "points": [[R, "h2" or "h2plus", file], ...], "right": R}.
"left" gets its bound from the helium atom (P3), "right" from the separated atoms (P7), a point from h2_check.py (P5) or from H2+
alone (P6). "upper" is a certificate for h2_check.py with the full repulsion; the energy of its vector is the upper bound on inf E0.

Exit code 0: PROVEN, with the interval. 1: UNKNOWN, no bound. 2: refused, or wrong usage. 3: internal error, also if a process
dies while a result is outstanding; see the last line on stderr. If one dies after all results have arrived, nothing is missing and
the code is 0. The interval is proven only if the code is 0 and the report is complete, down to its last line."""
import json
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import floor, isqrt
from pathlib import Path

from chemcert.source import imports, one_line, run

with imports(__name__):
    from flint import arb, ctx
    from chemcert.twoel import h2_check as h2, h2plus_check as h2plus, he_check as he
    from chemcert.twoel.h2plus_check import Refused, down, keys, need, no_float, rational, unique, up

FORMAT = "h2-depth-1"
MAX_BYTES, MAX_POINTS, MAX_PROCESSES = 10**5, 100, 64
LEFT, RIGHT = Fraction(578, 1000), Fraction(33)         # P8 asks for left <= LEFT and right >= RIGHT
FILE = re.compile(r"[A-Za-z0-9_-][A-Za-z0-9._-]{0,99}")
READ = {"h2": h2.read, "h2plus": h2plus.read, "helium": he.read}


# ---- one certificate: this runs in a process of its own ----

def bounds(job):
    """(kind, bytes) -> (lower, upper) as Fractions, upper None if there is none; or None if the checker proves nothing."""
    kind, data = job
    certificate = READ[kind](data)
    if kind == "h2":
        return h2.interval(certificate)                                             # P5
    if kind == "helium":
        return he.interval(certificate)
    R, even, odd = certificate
    e0, _ = h2plus.shifts(R, *(h2plus.enclose(p, a, R, parity) for parity, (a, p) in enumerate((even, odd))))
    return None if e0 is None else (Fraction(down(e0, 12)), None)                    # P6


# ---- the curve, in fractions ----

def near(R, helium):
    """P3: E0 >= this at R. It decreases with R, so it holds on all of (0, R]."""
    return helium + 1 / R


def far(R):
    """P7: E0 >= this at R. It increases with R, so it holds on all of [R, oo)."""
    with ctx.workprec(200):
        return Fraction(h2.between(-1 - 5 / arb(h2.exact(R)) - 9 * arb.pi()**2 / (4 * arb(h2.exact(R))**2), 12)[0])


def chord(p, q):
    """P2: (minimum over [R1, R2] of the bound from the line through (R, R^2 L) at both ends, the R where it is). p, q = (R, L)."""
    (R1, L1), (R2, L2) = p, q
    B = (R2**2 * L2 - R1**2 * L1) / (R2 - R1)
    A = R1**2 * L1 - B * R1                                                         # E0(R) >= A/R^2 + B/R
    if A > 0 and 1 / R2 < -B / (2 * A) < 1 / R1:
        return -B**2 / (4 * A), -2 * A / B
    return min((L1, R1), (L2, R2))


def lowest(points):
    """(lower bound on inf E0 over R > 0, where, the chord minima). P8: the first point has the bound `near`, the last one `far`, so
    their values hold on the half lines outside the list; the chords cover the rest."""
    chords = [chord(p, q) for p, q in zip(points, points[1:])]
    return *min(*chords, *((L, R) for R, L in points)), chords


def bond(points, top):
    """(a, b): E0 has a lowest value, and every R where it is taken lies in [a, b]; None if the bounds on the half lines do not show it.
    notes/h2-bond-length.md: with L <= E0(R1), L <= 0, and inf E0 <= top < 0, no such R has (R - R1)^2 < R1^2 (1 - L/top)."""
    if not min(points[0][1], points[-1][1]) > top:                                  # `far` is negative, so top < 0 from here on
        return None
    discs = []
    for R, L in points:
        square = R**2 * (1 - min(L, 0) / top)
        radius = Fraction(isqrt(floor(square * 10**12)), 10**6) if square > 0 else Fraction(0)    # a proposal, checked in the next line
        if square > 0 and not radius**2 <= square:
            raise ArithmeticError("the excluded distance is too large")
        discs.append((R - radius, R + radius))
    a, b = points[0][0], points[-1][0]
    while over := [right for left, right in discs if left < a < right]:              # a and b never pass an R that is not excluded
        a = max(over)
    while under := [left for left, right in discs if left < b < right]:
        b = min(under)
    if not a <= b:
        raise ArithmeticError("every distance is excluded")
    return a, b


# ---- the list ----

def read(data):
    """bytes -> file of the atom, file of the upper bound, left R, [(R, kind, file)], right R"""
    need(len(data) <= MAX_BYTES, f"more than {MAX_BYTES} bytes")
    try:
        value = json.loads(data.decode("ascii"), object_pairs_hook=unique, parse_float=no_float, parse_constant=no_float)
    except (ValueError, RecursionError) as error:
        raise Refused(f"not valid JSON: {error}") from None
    keys(value, ("format", "helium", "upper", "left", "points", "right"), "the list")
    need(value["format"] == FORMAT, f"format must be {FORMAT}")
    left, right, points = rational(value["left"], "left"), rational(value["right"], "right"), []
    need(left <= LEFT, f"left must be at most {LEFT}")
    need(right >= RIGHT, f"right must be at least {RIGHT}")
    need(type(value["points"]) is list and 0 < len(value["points"]) <= MAX_POINTS, f"points must be a list of 1 to {MAX_POINTS} entries")
    for point in value["points"]:
        need(type(point) is list and len(point) == 3 and point[1] in ("h2", "h2plus"), 'a point must be [R, "h2" or "h2plus", file]')
        points.append((rational(point[0], "R of a point"), *point[1:]))
    distances = [left, *(R for R, *_ in points), right]
    for one, two in zip(distances, distances[1:]):
        need(one < two, f"the distances must increase: {two} comes after {one}")
    for name in (value["helium"], value["upper"], *(file for *_, file in points)):
        need(type(name) is str and FILE.fullmatch(name), "a certificate must be the name of a file in the folder of the list")
    return value["helium"], value["upper"], left, points, right


def load(path):
    """The bytes of a certificate, cut off just above the largest size that a checker accepts; each `read` has its own limit."""
    with open(path, "rb") as file:
        return file.read(max(he.MAX_BYTES, h2.MAX_BYTES, h2plus.MAX_BYTES) + 1)


def parse(kind, name, data):
    """What the checker of this kind reads in the bytes. A refusal names the file."""
    try:
        return READ[kind](data)
    except (Refused, he.Refused) as error:
        raise Refused(f"{name}: {error}") from None


# ---- output ----

def report(arguments):
    """(exit code, text). Prints nothing, so that no verdict appears before every number is formatted."""
    if len(arguments) not in (1, 2) or not all(re.fullmatch("[1-9][0-9]?", n) and int(n) <= MAX_PROCESSES for n in arguments[1:]):
        return 2, f"usage: h2_depth_check.py LIST [PROCESSES, 1 to {MAX_PROCESSES}]"
    path, files, parsed = Path(arguments[0]), {}, {}
    try:
        with open(path, "rb") as file:
            helium, upper, left, points, right = read(file.read(MAX_BYTES + 1))
        for kind, name, R in (("helium", helium, None), ("h2", upper, None), *((kind, name, R) for R, kind, name in points)):
            if name not in files:                           # once, whatever its kinds: what is compared here is what is proven
                files[name] = load(path.parent / name)
            if (kind, name) not in parsed:
                parsed[kind, name] = parse(kind, name, files[name])
            certificate = parsed[kind, name]
            need(kind != "helium" or certificate[0] == 2, f"{name}: the nuclear charge is {certificate[0]}, not 2")
            need(R is None or certificate[0] == R, f"{name}: the certificate is for R = {certificate[0]}, the list says {R}")
            need(R is not None or kind != "h2" or certificate[4] == 1, f"{name}: with s < 1 the energy is no upper bound")
    except (Refused, OSError) as error:
        return 2, one_line(f"REFUSED: {error}")
    jobs = {(kind, name): (kind, files[name]) for kind, name in parsed}
    with ProcessPoolExecutor(int(arguments[1]) if arguments[1:] else min(len(jobs), os.cpu_count() or 1)) as pool:
        found = dict(zip(jobs, pool.map(bounds, jobs.values()), strict=True))        # a process that dies before its result is here raises
    for (_, name), ends in found.items():
        if ends is None:
            return 1, f"UNKNOWN: {name}: its checker proves no bound"
    atom, top = found["helium", helium][0], found["h2", upper][1]
    curve = [(left, near(left, atom)), *((R, found[kind, name][0]) for R, kind, name in points), (right, far(right))]
    bottom, place, chords = lowest(curve)
    if not bottom <= top:
        raise ArithmeticError("the lower bound is above the upper bound")
    ends = bond(curve, top)
    source = ["helium atom, for all smaller R too", *(name for *_, name in points), "separated atoms, for all larger R too"]
    rows = [f"  {str(R):>7}  {down(L, 9):>13}  {down(m, 9) if m is not None else '':>13}  {name}"
            for (R, L), m, name in zip(curve, [*(m for m, _ in chords), None], source, strict=True)]
    return 0, "\n".join([
        "PROVEN for the well depth D_e = -1 - inf E0(R) over all R > 0 of H2 with fixed nuclei, in hartree, rounded outwards:",
        f"  {down(-1 - top, 9)} <= D_e <= {up(-1 - bottom, 9)}",
        f"width {up(1000 * (top - bottom), 6)} mHa; {down(bottom, 9)} <= inf E0 <= {up(top, 9)}, the upper bound from {upper}",
        f"the lower bound on the curve is lowest near R = {down(place, 4)}",
        "no interval for the R where E0(R) is lowest: a bound for all smaller or all larger R is not above the upper bound" if ends is None
        else f"E0(R) has a lowest value, and every R where it is taken lies in {down(ends[0], 4)} <= R <= {up(ends[1], 4)} bohr (proof: notes/h2-bond-length.md)",
        f"E(He) >= {down(atom, 9)} from {helium}; the distances R, E0(R) >=, E0 >= between this R and the next one, and the source:", *rows,
        """Assumptions: two electrons, two protons as fixed points, Coulomb forces, no relativity, no radiation; D_e is not D_0 and not a
measured number; the proofs in notes/h2-well-depth.md, notes/h2-exact.md, notes/h2plus-exact.md and notes/two-electron-helium.md;
this program, h2_check.py, h2plus_check.py, he_check.py, Python and python-flint (FLINT) are correct."""])


def main(arguments):
    code, text = report(arguments)
    print(text)
    return code


if __name__ == "__main__":
    run(lambda: main(sys.argv[1:]))
