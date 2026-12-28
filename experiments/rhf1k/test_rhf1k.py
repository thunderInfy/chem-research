# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Tests that check.py accepts what it should and rejects what it should.

    uv run experiments/rhf1k/test_rhf1k.py
"""
import io
import json
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import check  # noqa: E402
from flint import arb, ctx  # noqa: E402

CERTS = Path(__file__).parent / "certificates"
GOOD = ("VERIFIED", "VERIFIED")
OPEN = ("UNKNOWN", "UNKNOWN")
FLOAT = (("insulator-64", "insulator-24", "-1.4551041458100"), ("strong-64", "strong-32", "-9.6110403746098"),
         ("two-pairs-64", "two-pairs-32", "-0.8338873571868"))


def load(name="insulator-24"):
    return json.loads((CERTS / f"{name}.json").read_text())


def verdict(cert):
    """The verdicts and what was printed."""
    lines = []
    return check.check(cert, out=lines.append), "\n".join(lines)


def text(x):
    x = Fr(x)
    return f"{x.numerator}/{x.denominator}"


def interval(name):
    cert = load(name)
    return Fr(cert["E_low"]), Fr(cert["E_high"])


def free(n, mu, g, eta, pairs=1):
    """V = 0 with exact levels and exact orbitals: everything in this certificate is true except a gap at every k."""
    points = []
    for i in range(n // 2 + 1):
        k = Fr(i, n)
        Gs = sorted(range(-5, 6), key=lambda G: (k + G) ** 2)[:pairs]
        points.append({"levels": [text((k + G) ** 2 - Fr(1, 10**12)) for G in Gs], "first_G": -5,
                       "C": [["1" if a == G else "0" for G in Gs] for a in range(-5, 6)]})
    model = {**check.rhf1.FIXED, "k": "full zone", "pairs_per_cell": pairs, "V": {}, "kappa": "1"}
    return {"format": "rhf1k/1", "model": model, "precision_bits": 192, "E_low": "-1", "E_high": "9",
            "proof": {"n": n, "ecut": "25", "rho": {}, "gap": {"mu": text(mu), "g": text(g)}, "eta": text(eta),
                      "density_strip": {"eta": text(eta), "r": text(eta)}, "points": points}}


class Accepts(unittest.TestCase):
    def test_wide_and_narrow_agree(self):
        """Fewer k-points give a wider enclosure of the same number, never a different one."""
        for names in (("insulator-8", "insulator-24", "insulator-64"), ("strong-32", "strong-64"),
                      ("two-pairs-32", "two-pairs-64")):
            for wide, narrow in zip(names, names[1:]):
                (a, b), (c, d) = interval(wide), interval(narrow)
                with self.subTest(wide):
                    self.assertTrue(a < c < d < b)

    def test_independent_energies(self):
        """Values printed by compare.py: finite differences with 128 points, 12 k-points."""
        for name, wide, E in FLOAT:
            low, high = interval(name)
            with self.subTest(name):
                self.assertLess(max(low - Fr(E), Fr(E) - high), Fr(1, 10**11))
                low, high = interval(wide)
                self.assertTrue(low < Fr(E) < high)

    def test_four_point_energies_are_outside(self):
        """The certified energies of rhf1 on 4 k-points are proven to differ from the full-zone energies."""
        for name in ("insulator", "strong"):
            old = json.loads((CERTS.parents[1] / "rhf1" / "certificates" / f"{name}.json").read_text())
            low, high = interval(f"{name}-64")
            with self.subTest(name):
                self.assertFalse(Fr(old["E_low"]) <= high and low <= Fr(old["E_high"]))


class Constants(unittest.TestCase):
    def test_free_electrons_have_no_gap(self):
        """V = 0, one pair: levels 1 and 2 touch at k = 1/2. An odd grid misses that point and has the gap 1/n, and every
        eigenvalue claim is true. For large n condition (4) then fails only by a relative O(1/n): a smaller constant
        in front of |zeta| would pass."""
        for n in (5, 25, 101):
            mu, g = Fr(1, 4) + Fr(1, 4 * n * n), Fr(1, 2 * n) * (1 - Fr(1, 10**6))
            with self.subTest(n=n):
                result, printed = verdict(free(n, mu, g, Fr(1, 10**9)))
                self.assertEqual(result, OPEN)
                self.assertIn("strip", printed)
        self.assertLess(abs(g - Fr(1, 2 * n)), Fr(1, 10**6))
        for n, pairs, mu in ((8, 1, Fr(1, 4)), (8, 2, Fr(1)), (9, 2, Fr(1))):     # the touching point is on the grid
            result, printed = verdict(free(n, mu, Fr(1, 1000), Fr(1, 10**9), pairs))
            with self.subTest(n=n, pairs=pairs):
                self.assertEqual(result, OPEN)
                self.assertIn("gap", printed)

    def test_aliasing_formula(self):
        """Against the formulas of the note, with numbers for which they are easy: T = 4, eta = 3/10, r = 0 or 1/8."""
        ctx.prec = 128
        for r in (Fr(0), Fr(1, 8)):
            eta = Fr(3, 10)
            top = arb(4) - arb(check.q(eta * eta + r))
            R = (4 + (Fr(12, 10) + r) ** 2)
            want = 6 * arb(check.q(R)).sqrt() / ((arb.pi() * 6).exp() - 1)          # N = 3, n = 10: 2 pi eta n = 6 pi
            got = check.aliasing(3, 10, top, Fr(10), eta, r)
            self.assertTrue(abs(got - want) < arb(10) ** -20)

    def test_strip_condition_at_its_edge(self):
        """The largest allowed |zeta| is sqrt(2g + mu + v - r) - sqrt(g + mu + v)."""
        ctx.prec = 128
        n, g, top, r = 10, Fr(7, 2), arb(2), Fr(3, 4)          # sqrt(8.25) - sqrt(5.5)
        edge = float((arb(33) / 4).sqrt() - (arb(11) / 2).sqrt())
        eta = Fr((edge**2 - 1 / 400) ** 0.5)
        check.aliasing(1, n, top, g, eta - Fr(1, 10**9), r)
        with self.assertRaisesRegex(check.Undecided, "strip"):
            check.aliasing(1, n, top, g, eta + Fr(1, 10**9), r)


def at(*path_and_new):
    *path, new = path_and_new

    def edit(cert):
        for key in path[:-1]:
            cert = cert[key]
        cert[path[-1]] = new(cert[path[-1]]) if callable(new) else new
    return edit


def plus(x):
    return lambda old: text(Fr(old) + Fr(x))


class Rejects(unittest.TestCase):
    def test_bounds_too_tight(self):
        cert = load()
        low, high = Fr(cert["E_low"]), Fr(cert["E_high"])
        w = (high - low) / 50
        self.assertEqual(verdict(dict(cert, E_low=text(low + w)))[0], ("UNKNOWN", "VERIFIED"))
        self.assertEqual(verdict(dict(cert, E_high=text(high - w)))[0], ("VERIFIED", "UNKNOWN"))
        self.assertEqual(verdict(dict(cert, E_low=text(high + w), E_high="0"))[0], ("REFUTED", "VERIFIED"))
        self.assertEqual(verdict(dict(cert, E_low="-9", E_high=text(low - w)))[0], ("VERIFIED", "REFUTED"))

    def test_altered_fields(self):
        """Every field of the proof and of the model, changed in the direction in which it could cheat."""
        p, tiny = "proof", "1e-7"
        edits = {
            "V1 up": at("model", "V", "1", plus(tiny)), "V1 down": at("model", "V", "1", plus("-" + tiny)),
            "V2": at("model", "V", "2", plus(tiny)), "V3": at("model", "V", "3", "1e-5"),
            "kappa up": at("model", "kappa", plus(tiny)), "kappa down": at("model", "kappa", plus("-" + tiny)),
            "pairs": at("model", "pairs_per_cell", 2),
            "ecut": at(p, "ecut", "16"),
            "rho up": at(p, "rho", "1", plus("1e-3")), "rho down": at(p, "rho", "1", plus("-1e-3")),
            "mu up": at(p, "gap", "mu", plus("1e-3")), "mu down": at(p, "gap", "mu", plus("-1e-3")),
            "g": at(p, "gap", "g", plus("1e-3")),
            "eta too large": at(p, "eta", plus("1e-5")), "eta too small": at(p, "eta", "0.14"),
            "density eta too large": at(p, "density_strip", "eta", plus("1e-5")),
            "density eta too small": at(p, "density_strip", "eta", "0.03"),
            "r too large": at(p, "density_strip", "r", plus("1e-2")), "r too small": at(p, "density_strip", "r", "1e-12"),
            "level up": at(p, "points", 3, "levels", 0, plus("1e-12")),
            "level down": at(p, "points", 3, "levels", 0, plus("-" + tiny)),
            "first_G": at(p, "points", 3, "first_G", lambda G: G + 1),
            "orbital": at(p, "points", 3, "C", 9, 0, plus("1e-3")),
            "zero orbital": at(p, "points", 0, "C", [["0"], ["0"]]),
            "points swapped": lambda c: c[p]["points"].reverse(),
        }
        for what, edit in edits.items():
            cert = load()
            edit(cert)
            with self.subTest(what):
                self.assertNotEqual(verdict(cert)[0], GOOD)

    def test_grid_too_coarse(self):
        """The 8-point certificate thinned to 2 points: all its claims at the points stay true, the cover fails."""
        cert = load("insulator-8")
        cert["proof"].update(n=2, points=cert["proof"]["points"][::4])
        cert.update(E_low="-99", E_high="99")
        for eta in (cert["proof"]["eta"], "1e-9"):
            cert["proof"].update(eta=eta, density_strip={"eta": eta, "r": "1e-9"})
            result, printed = verdict(cert)
            self.assertEqual(result, OPEN)
            self.assertIn("strip", printed)

    def test_too_few_points_for_the_claim(self):
        """The 64-point certificate thinned to 32 points proves a wider enclosure, not the claimed one."""
        cert = load("insulator-64")
        cert["proof"].update(n=32, points=cert["proof"]["points"][::2])
        self.assertNotEqual(verdict(cert)[0], GOOD)
        self.assertEqual(verdict(dict(cert, E_low="-1.46", E_high="-1.45"))[0], ("UNKNOWN", "UNKNOWN"))   # eta too big
        cert["proof"].update(eta="0.15", density_strip={"eta": "0.1", "r": "0.1"})
        self.assertEqual(verdict(dict(cert, E_low="-1.46", E_high="-1.45"))[0], GOOD)

    def test_malformed(self):
        p = "proof"
        edits = [at("format", "rhf1/1"), at("extra", 1), at("precision_bits", 10), at("E_low", -1.5), at("E_low", "nan"),
                 at("E_low", "5"), at("E_high", None), at("model", "kappa", "-1/4"), at("model", "kappa", 0.25),
                 at("model", "k", "grid"), at("model", "grid", {"n": 4, "shift": "0"}), at("model", "spin_factor", True),
                 at("model", "pairs_per_cell", 0), at("model", "V", "0", "1"), at("model", "V", "1", "x"),
                 at(p, "n", 23), at(p, "n", 26), at(p, "n", "24"), at(p, "n", 0), at(p, "extra", 1), at(p, "ecut", "-1"),
                 at(p, "rho", "0", "2"), at(p, "rho", "1", 0.1), at(p, "gap", "g", "0"), at(p, "gap", "g", "-1"),
                 at(p, "gap", {"mu": "0"}), at(p, "eta", "0"), at(p, "eta", "-0.1"), at(p, "eta", 0.1),
                 at(p, "density_strip", "r", "0"), at(p, "density_strip", "eta", "-1"), at(p, "points", None),
                 at(p, "points", 0, "levels", []), at(p, "points", 0, "levels", ["-2", "-1"]), at(p, "points", 0, "C", []),
                 at(p, "points", 0, "C", 0, []), at(p, "points", 0, "C", 0, ["1", "0"]), at(p, "points", 0, "C", 0, [1.0]),
                 at(p, "points", 0, "first_G", "0"), at(p, "points", 0, "occ", "1"),
                 lambda c: c.pop(p), lambda c: c["model"].pop("k"), lambda c: c[p].pop("eta"),
                 lambda c: c[p].pop("density_strip"), lambda c: c[p]["points"].pop()]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "c.json"
            for i, edit in enumerate(edits):
                cert = load()
                edit(cert)
                path.write_text(json.dumps(cert))
                with self.subTest(i), redirect_stdout(io.StringIO()) as printed:
                    self.assertEqual(check.main([str(path)]), 1)
                    self.assertIn("MALFORMED", printed.getvalue())

    def test_exit_status(self):
        cert = load("insulator-8")
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "c.json"
            for c, want in ((cert, 0), (dict(cert, E_low=cert["E_high"]), 1)):
                path.write_text(json.dumps(c))
                self.assertEqual(subprocess.run([sys.executable, check.__file__, str(path)], capture_output=True).returncode, want)
        self.assertEqual(subprocess.run([sys.executable, check.__file__], capture_output=True).returncode, 1)


if __name__ == "__main__":
    unittest.main()
