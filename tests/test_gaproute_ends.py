"""The last step of experiments/gaproute/check.py, from the numbers to the two ends of the interval, against Theorems A and B.

`check.check()` runs as it is. The functions that compute its inputs are replaced by ones that return chosen numbers, so this is a test of the
assembly on chosen numbers. It proves nothing about the inputs, and the same team wrote the test and the program.

`exact_ends` is written from notes/gap-route.md, in fractions, before the last lines of `check.check()` were consulted for this test:
  section 3, (H1) to (H3): "at every k of every wedge", so eps and mbar are the largest over the wedges and mu is the smallest;
  section 3, the line "Put delta = ..." and the display of B0, q, R: means over the zone;
  section 4: "the mean over B is the weighted mean over the wedges", with the shares 3/8, 3/8, 1/4 of Lemma 4, and one prism in Lemma 5;
  section 3, the displays of Theorem A and Theorem B; n = 1 for fcc and 2 for hcp (section 0).

    uv run python tests/test_gaproute_ends.py       # prints the agreement and the table of the errors made on purpose
"""
import importlib.util
import itertools
import random
import tempfile
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, arb_mat, ctx
from plain_imports import PlainImports

FOLDER = Path(__file__).resolve().parent.parent / "experiments" / "gaproute"
GAPROUTE = PlainImports(FOLDER)
with ctx.workprec(ctx.prec), GAPROUTE:          # core.py sets the precision when it is imported
    import check
    import core

SHARES = {"fcc": (Fr(3, 8), Fr(3, 8), Fr(1, 4)), "hcp": (Fr(1),)}
ATOMS = {"fcc": 1, "hcp": 2}


def exact_ends(name, v):
    """The ends of Theorems A and B. v: eps, mu, mbar, energy, q, res with one value per wedge; beta, s2 = |s|_h^2, tau, a, ck."""
    def mean(x):
        return sum(w * y for w, y in zip(SHARES[name], x, strict=True))
    n, eps, mu, mbar = ATOMS[name], max(v["eps"]), min(v["mu"]), max(v["mbar"])
    q, res = mean(v["q"]), mean(v["res"])
    delta = v["beta"] + mu / (1 + eps)
    b0 = 2 * mean(v["energy"]) - v["s2"] / 2
    first = 2 * mbar * q / (1 - eps)
    lower = b0 - first - 2 * res / (delta * (1 - eps)) - 2 * n * v["tau"]
    upper = b0 + first + (v["a"] + 2 * v["ck"] * q)**2 / 2 + 2 * n * v["tau"]
    return lower, upper


# --- the chosen numbers -----------------------------------------------------------------------------------------------------------------

PER_WEDGE = "eps", "mu", "mbar", "energy", "q", "res"


def numbers(**v):
    return {k: tuple(Fr(y) for y in x.split()) if k in PER_WEDGE else Fr(x) for k, x in v.items()}


# The largest eps, the smallest mu and the largest mbar of fcc are on three different wedges, and each moves from set to set. In "real" the
# sizes are those of experiments/gaproute/results; how they are spread over the three wedges is invented.
SETS = {
    "fcc": {
        "large 1": numbers(eps="0.31 0.12 0.23", mu="0.52 0.21 0.37", mbar="0.91 0.73 1.27", energy="-0.81 -0.47 -1.13", q="0.11 0.07 0.19",
                           res="0.35 0.62 0.18", beta="300/1024", s2="0.83", tau="0.17", a="0.41", ck="0.57"),
        "large 2": numbers(eps="0.14 0.33 0.27", mu="0.47 0.66 0.29", mbar="1.43 0.58 0.97", energy="-0.39 -1.21 -0.74", q="0.13 0.09 0.05",
                           res="0.27 0.44 0.93", beta="717/1024", s2="0.46", tau="0.23", a="0.72", ck="0.94"),
        "real": numbers(eps="2.1e-5 3.3e-5 4.4e-5", mu="0.0827 0.0911 0.0874", mbar="0.41 0.4377 0.39", energy="-0.41 -0.38 -0.43",
                        q="5.1e-11 4.3e-11 6.9e-11", res="8.1e-10 7.7e-10 1.2e-9", beta="51/1024", s2="1.18", tau="1.8e-11", a="8.6e-7",
                        ck="9.64"),
    },
    "hcp": {
        "large 1": numbers(eps="0.31", mu="0.52", mbar="1.27", energy="-1.62", q="0.11", res="0.35", beta="300/1024", s2="0.83", tau="0.17",
                           a="0.41", ck="0.57"),
        "large 2": numbers(eps="0.26", mu="0.29", mbar="0.88", energy="-0.74", q="0.15", res="0.93", beta="717/1024", s2="0.46", tau="0.23",
                           a="0.72", ck="0.94"),
        "real": numbers(eps="2.55e-4", mu="0.0832", mbar="0.5556", energy="-0.81", q="5.8e-10", res="3.3e-9", beta="51/1024", s2="2.38",
                        tau="2.4e-11", a="3.1e-7", ck="9.53"),
    },
}
CASES = [(name, label) for name, sets in SETS.items() for label in sets]
COLUMNS = 2


def radii_of(label, v):
    """1e-3 for every number but beta, which is an exact fraction of the certificate. With the sizes of a real run a thousandth of the number
    instead, because q and R are far below 1e-3."""
    def radius(x):
        return abs(x) / 1000 if label == "real" else Fr(1, 1000)
    return {k: tuple(map(radius, x)) if k in PER_WEDGE else Fr(0) if k == "beta" else radius(x) for k, x in v.items()}


# --- check.check() on these numbers -----------------------------------------------------------------------------------------------------

def certificate(name, beta):
    """A file that check.read() accepts. Only its beta is used; the frames differ in degree, which tells them apart."""
    cr, nk = core.CRYSTALS[name], 9
    g, _ = core.lattice(cr, nk)
    data = {"crystal": np.array(name), "s": check.shuffle(np.arange(1, 4, dtype=np.int64)), "shift": np.zeros(COLUMNS, dtype=np.int64),
            "u": check.shuffle(np.arange(COLUMNS * len(g), dtype=np.int64))}
    data |= {k: np.array(x, dtype=np.int64) for k, x in (("nk", nk), ("nq", 9), ("columns", COLUMNS), ("beta1024", int(beta * 1024)))}
    return data | {f"c{i}": np.ones((i + 1, 1, 1, cr.atoms, COLUMNS)) for i in range(len(cr.wedges))}


def matrix(i):
    """C = <c (1-F) c*> on wedge i, chosen."""
    return [[Fr(3 + i), Fr(1, 2 + i)], [Fr(1, 2 + i), Fr(5 - i * i)]]


def run(program, name, v, radii=None):
    """What program.check() returns with v as its inputs, and what it gave to the functions that were replaced."""
    seen, cr = {"gap": []}, core.CRYSTALS[name]

    def value(key, wedge=None):
        x, r = v[key], radii[key] if radii else 0
        if wedge is not None:
            x, r = x[wedge], r[wedge] if radii else 0
        return core.ball(x) + (arb(0, core.upper(core.ball(r))) if r else 0)        # called after check() has set the precision

    def place(wedge, gr, frame):
        i = cr.wedges.index(wedge)
        assert gr is grams and frame.shape[0] == i + 1
        return i

    def frame_bounds(_, wedge, gr, frame):
        i = place(wedge, gr, frame)
        return value("eps", i), value("mu", i), value("mbar", i)

    def integrals(_, wedge, gr, frame):
        i = place(wedge, gr, frame)
        return value("energy", i), value("q", i), value("res", i), arb_mat([[core.ball(x) for x in row] for row in matrix(i)])

    def density_distance(_, pot, g, n, u, c, u_norm):
        assert pot is potential
        seen.update(density=c, u_norm=u_norm)
        return value("a"), value("ck")

    def make_potential(*_):
        potential.tau, potential.s_norm2 = value("tau"), value("s2")
        return potential
    potential = SimpleNamespace(g=(), tau=None, s_norm2=None)
    grams = SimpleNamespace(s=arb_mat([[arb("1.75"), arb("0.5")], [arb("0.5"), arb("0.25")]]))
    with pytest.MonkeyPatch.context() as patch:
        for function in frame_bounds, integrals, density_distance:
            patch.setattr(program, function.__name__, function)
        patch.setattr(program, "gap", lambda _, pot, beta, sizes: seen["gap"].append((pot is potential, beta)))
        patch.setattr(program, "log", lambda *_: None)
        patch.setattr(core, "potential", make_potential)
        patch.setattr(core, "grams", lambda *_: grams)
        seen["out"] = program.check(certificate(name, v["beta"]))
    return seen


def both_ends(seen):
    return Fr(seen["out"]["lower"]), Fr(seen["out"]["upper"])


CLOSE = Fr(1, 10**35)           # 128 bits are 38 digits, and the ends are below 10


def look_exact(program, name, label):
    """What is wrong with the interval for exact inputs, and by how much: {complaint: number}. An end is "false" if it is on the wrong side of
    the end of the theorem, and "too wide" if the interval is true but not the one of the theorem."""
    v, bad = SETS[name][label], {}
    seen = run(program, name, v)
    (lower, upper), (low, high) = exact_ends(name, v), both_ends(seen)
    for text, excess, allowed in (("lower end false", low - lower, 0), ("upper end false", upper - high, 0),
                                  ("lower end too wide", lower - low, CLOSE), ("upper end too wide", high - upper, CLOSE)):
        if excess > allowed:
            bad[text] = excess
    for i, j in itertools.product(range(COLUMNS), repeat=2):
        a, b = check.ends(seen["density"][i, j])
        exact = sum(w * matrix(k)[i][j] for k, w in enumerate(SHARES[name]))
        if not (a <= exact <= b and b - a < CLOSE):
            bad["density matrix"] = max(bad.get("density matrix", 0), abs(a - exact), abs(b - exact))
    return bad


def corners(v, radii, tries=600):
    """Corners of the box of the inputs: all those where each kind of input has one sign on all wedges, and `tries` random ones."""
    kinds = [k for k in v if k != "beta"]

    def corner(sign):
        return {k: tuple(y + sign(k) * r for y, r in zip(x, radii[k], strict=True)) if k in PER_WEDGE else x if k == "beta" else x + sign(k) * radii[k]
                for k, x in v.items()}
    for signs in itertools.product((-1, 1), repeat=len(kinds)):
        yield corner(dict(zip(kinds, signs, strict=True)).__getitem__)
    rng = random.Random(1)
    for _ in range(tries):
        yield corner(lambda _: rng.choice((-1, 1)))


@lru_cache
def worst(name, label):
    """The lowest lower end and the highest upper end of the corners, and their number."""
    v = SETS[name][label]
    ends = [exact_ends(name, c) for c in corners(v, radii_of(label, v))]
    return min(x for x, _ in ends), max(x for _, x in ends), len(ends)


def ball_ends(program, name, label):
    v = SETS[name][label]
    return both_ends(run(program, name, v, radii_of(label, v)))


def look_balls(program, name, label):
    """The same for inputs that are balls: the interval must contain the two ends of every corner."""
    (lower, upper, _), (low, high) = worst(name, label), ball_ends(program, name, label)
    return {text: x for text, x in (("lower end false, balls", low - lower), ("upper end false, balls", upper - high)) if x > 0}


def complaints(program, name):
    """{complaint: (largest size, its set)} over all sets of a crystal."""
    found = {}
    for label, look in itertools.product(SETS[name], (look_exact, look_balls)):
        try:
            bad = look(program, name, label)
        except core.Bad as e:
            bad = {f"refused: {e}": Fr(0)}
        for text, size in bad.items():
            found[text] = max(found.get(text, (Fr(-1), "")), (size, label))
    return found


@pytest.mark.parametrize(("name", "label"), CASES)
def test_the_ends_are_those_of_the_theorems(name, label):
    assert look_exact(check, name, label) == {}


@pytest.mark.parametrize(("name", "label"), CASES)
def test_balls_contain_the_ends_of_every_corner(name, label):
    assert look_balls(check, name, label) == {}
    # and the interval is not wide for another reason: at most 2 % wider than these corners ask for
    (lower, upper, count), (low, high) = worst(name, label), ball_ends(check, name, label)
    assert count == 2**10 + 600 and high - low < Fr("1.02") * (upper - lower)


@pytest.mark.parametrize("name", SETS)
def test_the_other_things_that_are_passed_on(name):
    """beta of the file goes to the gap, once; |u|^2 <= 1 + |S - 1| goes to the density; the decimals are rounded outward."""
    v = SETS[name]["large 1"]
    seen = run(check, name, v)
    assert seen["gap"] == [(True, v["beta"])]
    norm2 = Fr(3, 4)**2 + 2 * Fr(1, 2)**2 + Fr(3, 4)**2         # |S - 1|_F^2 for the S in run()
    low, high = (x**2 - 1 for x in check.ends(seen["u_norm"]))
    assert low > 0 and norm2 <= high**2 and low**2 < norm2 + Fr(1, 10**8)
    (low, high), out = both_ends(seen), seen["out"]
    assert 0 <= low - Fr(out["lower_decimal"]) < Fr(1, 10**14) and 0 <= Fr(out["upper_decimal"]) - high < Fr(1, 10**14)


@pytest.mark.parametrize("name", SETS)
def test_a_hypothesis_that_fails_on_one_wedge_is_refused(name):
    """(H2) and (H3) are asked of every wedge. A ball that reaches over the edge is refused too."""
    v = SETS[name]["large 1"]
    for i in range(len(SHARES[name])):
        for key, x, text in ("eps", Fr(1), "H2"), ("eps", Fr("0.9995"), "H2"), ("mu", Fr(0), "H3"), ("mu", Fr("0.0005"), "H3"):
            changed = v | {key: v[key][:i] + (x,) + v[key][i + 1:]}
            with pytest.raises(core.Bad, match=text):
                run(check, name, changed, radii_of("large 1", changed))


@pytest.mark.parametrize("name", SETS)
def test_the_precision_of_the_caller_does_not_matter(name):
    results = []
    for bits in 24, 53, 128, 700:
        with ctx.workprec(bits):
            results.append(both_ends(run(check, name, SETS[name]["large 1"])))
    assert results == results[:1] * 4


# --- errors made on purpose -------------------------------------------------------------------------------------------------------------

B0, DELTA, THETA = "b0 = 2 * energy - pot.s_norm2 / 2", "delta = ball(beta) + mu / (1 + eps)", "theta = 2 * cr.atoms * pot.tau"
FRAME, RESIDUAL = "frame_loss = 2 * mbar * upper(q) / (1 - eps)", "residual = 2 * upper(res) / (delta * (1 - eps))"
LOW, HIGH = "low = b0 - frame_loss - residual - theta", "high = b0 + frame_loss + (a + 2 * ck * upper(q))**2 / 2 + theta"
ENDS = "lo, hi = ends(low)[0], ends(high)[1]"
OVER = "eps, mu, mbar = eps.max(e1), m1 if mu is None else mu.min(m1), mbar.max(m2)"
MEANS = "energy, q, res, dens = energy + w * x[0], q + w * x[1], res + w * x[2], dens + x[3] * w"
LOOP = "for wedge, share, c in zip(cr.wedges, shares, frames, strict=True):"
# name: (line of check.check(), what is changed in it, what stands there instead)
FAULTS = {
    "sign of the frame loss, lower end": (LOW, "- frame_loss", "+ frame_loss"),
    "sign of the residual loss": (LOW, "- residual", "+ residual"),
    "sign of 2nτ, lower end": (LOW, "- theta", "+ theta"),
    "sign of the frame loss, upper end": (HIGH, "+ frame_loss", "- frame_loss"),
    "sign of the square": (HIGH, "+ (a", "- (a"),
    "sign of 2nτ, upper end": (HIGH, "+ theta", "- theta"),
    "sign of 2c_K q": (HIGH, "a + 2", "a - 2"),
    "sign of ½‖s‖²": (B0, "- pot", "+ pot"),
    "sign of μ/(1+ε) in δ": (DELTA, "+ mu", "- mu"),
    "2 dropped: energy": (B0, "2 * energy", "energy"),
    "½ dropped: ‖s‖²": (B0, "s_norm2 / 2", "s_norm2"),
    "2 dropped: frame loss": (FRAME, "2 * mbar", "mbar"),
    "2 dropped: residual loss": (RESIDUAL, "2 * upper", "upper"),
    "2 dropped: c_K q": (HIGH, "2 * ck", "ck"),
    "2 dropped: nτ": (THETA, "2 * cr", "cr"),
    "½ dropped: the square": (HIGH, "**2 / 2", "**2"),
    "2c_K q dropped": (HIGH, " + 2 * ck * upper(q)", ""),
    "(1−ε) dropped: frame loss": (FRAME, " / (1 - eps)", ""),
    "(1−ε) dropped: residual loss": (RESIDUAL, "(delta * (1 - eps))", "delta"),
    "(1+ε) replaced by 1": (DELTA, "(1 + eps)", "1"),
    "β dropped in δ": (DELTA, "ball(beta) + ", ""),
    "δ dropped": (RESIDUAL, "(delta * (1 - eps))", "(1 - eps)"),
    "2nτ on the upper end only": (LOW, " - theta", ""),
    "2nτ on the lower end only": (HIGH, " + theta", ""),
    "frame loss on the upper end only": (LOW, " - frame_loss", ""),
    "frame loss on the lower end only": (HIGH, " + frame_loss", ""),
    "n wrong in 2nτ (2 for fcc, 1 for hcp)": (THETA, "cr.atoms", "(3 - cr.atoms)"),
    "a and c_K exchanged": ("a, ck = density_distance(", "a, ck", "ck, a"),
    "ε: smallest wedge": (OVER, "eps.max(e1)", "(e1 if mu is None else eps.min(e1))"),
    "ε: last wedge": (OVER, "eps.max(e1)", "e1"),
    "ε: first wedge": (OVER, "eps.max(e1)", "(e1 if mu is None else eps)"),
    "μ: largest wedge": (OVER, "mu.min(m1)", "mu.max(m1)"),
    "μ: last wedge": (OVER, "m1 if mu is None else mu.min(m1)", "m1"),
    "μ: first wedge": (OVER, "mu.min(m1)", "mu"),
    "m̄: smallest wedge": (OVER, "mbar.max(m2)", "(m2 if mu is None else mbar.min(m2))"),
    "m̄: last wedge": (OVER, "mbar.max(m2)", "m2"),
    "m̄: first wedge": (OVER, "mbar.max(m2)", "(m2 if mu is None else mbar)"),
    "equal shares": ("w = ball(share)", "share", "Fr(1, len(shares))"),
    "shares in reverse order": (LOOP, "shares", "shares[::-1]"),
    "q: largest wedge for the mean": (MEANS, "q + w * x[1]", "q.max(x[1])"),
    "R: largest wedge for the mean": (MEANS, "res + w * x[2]", "res.max(x[2])"),
    "density without the share": (MEANS, "x[3] * w", "x[3]"),
    "radius of q lost: frame loss": (FRAME, "upper(q)", "q.mid()"),
    "radius of q lost: the square": (HIGH, "upper(q)", "q.mid()"),
    "radius of R lost": (RESIDUAL, "upper(res)", "res.mid()"),
    "ends of the ball exchanged, lower end": (ENDS, "ends(low)[0]", "ends(low)[1]"),
    "ends of the ball exchanged, upper end": (ENDS, "ends(high)[1]", "ends(high)[0]"),
}
ONE_WEDGE = {k for k in FAULTS if "wedge" in k or "share" in k}         # with the one wedge of hcp, share 1, these change no number


def changed_program(folder, fault=None):
    """check.py with one change, as a file in `folder`, imported from there with the core of this file."""
    text = (FOLDER / "check.py").read_text()
    if fault:
        line, old, new = FAULTS[fault]
        assert text.count(line) == 1 and line.count(old) == 1, fault
        text = text.replace(line, line.replace(old, new))
    path = Path(folder) / f"changed{len(list(Path(folder).iterdir()))}.py"          # a new name each time: no stale bytecode
    path.write_text(text)
    spec = importlib.util.spec_from_file_location("gaproute_ends_changed", path)
    module = importlib.util.module_from_spec(spec)
    with GAPROUTE:
        spec.loader.exec_module(module)
    assert module.core is core
    return module


@pytest.mark.parametrize("name", SETS)
def test_an_unchanged_copy_is_not_reported(name, tmp_path):
    assert complaints(changed_program(tmp_path), name) == {}


@pytest.mark.parametrize("fault", FAULTS)
def test_errors_made_on_purpose_are_reported(fault, tmp_path):
    program = changed_program(tmp_path, fault)
    assert complaints(program, "fcc")
    assert bool(complaints(program, "hcp")) == (fault not in ONE_WEDGE)


def main():
    for name, label in CASES:
        (lower, upper), (low, high) = exact_ends(name, SETS[name][label]), both_ends(run(check, name, SETS[name][label]))
        print(f"{name} {label}: exact {float(lower):.12f} {float(upper):.12f}, ours outside by {float(lower - low):.1e} {float(high - upper):.1e}")
        (lower, upper, count), (low, high) = worst(name, label), ball_ends(check, name, label)
        print(f"   balls: {count} corners, ours outside by {float(lower - low):.1e} {float(high - upper):.1e}, width {float(high - low):.4g}, "
              f"{float((high - low) / (upper - lower)):.5f} of what the corners ask for")
    with tempfile.TemporaryDirectory() as folder:
        for fault in (None, *FAULTS):
            program = changed_program(folder, fault)
            for name in SETS:
                found = [f"{text} {float(size):.2g} ({label})" for text, (size, label) in complaints(program, name).items()]
                print(f"{fault or 'no change'} | {name} | {'; '.join(found) or 'not reported'}")


if __name__ == "__main__":
    main()
