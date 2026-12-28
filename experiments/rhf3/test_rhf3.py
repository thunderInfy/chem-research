# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Tests that check.py accepts what it should and rejects what it should, mostly on the smallest certificate.

    uv run experiments/rhf3/test_rhf3.py                  # everything
    uv run experiments/rhf3/test_rhf3.py Accepts Rejects  # some classes
"""
import copy
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Fr
from functools import cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import check  # noqa: E402
from flint import arb, ctx, fmpq, fmpq_mat, fmpz_mat  # noqa: E402

CERTS = Path(__file__).parent / "certificates"
GOOD = ("VERIFIED", "VERIFIED")
V3, V8, V11 = {"1 1 1": 1, "1 1 -1": -1}, {"2 2 0": 1, "2 -2 0": -1}, {"3 1 1": 1, "3 1 -1": 1, "3 -1 -1": -1}


@cache
def raw():
    return (CERTS / "tiny.json").read_text()


def load():
    return json.loads(raw())


def quiet(cert):
    return check.check(cert, out=lambda s: None)


def text(x):
    x = Fr(x)
    return f"{x.numerator}/{x.denominator}"


def below(x):
    """A rational number less than 1e-29 below the ball x."""
    return Fr(int((x * 10**30).floor().unique_fmpz()) - 1, 10**30)


def proven(cert):
    """The proven lower and upper bound themselves, as balls."""
    ctx.prec = cert["precision_bits"]
    model = check.Model(cert["model"])
    ks = [tuple(Fr(x) for x in k) for k in cert["kpoints"]]
    sizes = model.orbit_sizes(ks)
    return check.lower_bound(cert, model, ks, sizes)[0], check.upper_bound(cert["upper"], model, ks, sizes)[0]


@cache
def tiny():
    low, up = proven(load())
    return below(low), below(up) + Fr(2, 10**30)


def gamma_only(pairs, ecut_up="3"):
    """V = 0, one k-point, uniform density: the levels are u |G|^2, so E_min is known."""
    ctx.prec = 192
    model = {**check.FIXED, "a_bohr": "8", "grid": 1, "pairs_per_cell": pairs, "V_ry": {}}
    waves = check.plane_waves((0, 0, 0), Fr(ecut_up))
    order = sorted(range(len(waves)), key=lambda i: sum(x * x for x in waves[i]))[:pairs]
    u = check.Model(model).unit
    levels = sorted(sum(x * x for x in G) for G in check.plane_waves((0, 0, 0), 12))[:pairs + 1]
    E = 2 * u * sum(levels[:pairs])
    cert = {"format": "rhf3/1", "model": model, "precision_bits": 192, "E_low": "0", "E_high": "0",
            "kpoints": [["0", "0", "0"]],
            "lower": {"ecut": "12", "level_max": "3", "rho": {}, "levels": [[text(below(u * n)) for n in levels]]},
            "upper": {"ecut": ecut_up, "C": [[[int(i == j) for i in range(len(waves))] for j in order]]}}
    return cert, below(E)


class Accepts(unittest.TestCase):
    def test_certificate(self):
        self.assertEqual(quiet(load()), GOOD)

    def test_free_electrons(self):
        """E = 2 u sum |G|^2 over the lowest N plane waves; N = 3 and 10 are degenerate at the Fermi level."""
        e = Fr(1, 10**25)
        for pairs, shell in ((1, "3"), (3, "3"), (9, "3"), (10, "4")):
            cert, E = gamma_only(pairs, shell)
            with self.subTest(pairs=pairs):
                self.assertEqual(quiet(dict(cert, E_low=text(E - e), E_high=text(E + e))), GOOD)
                self.assertEqual(quiet(dict(cert, E_low=text(E + e), E_high="999")), ("REFUTED", "VERIFIED"))
                self.assertNotEqual(quiet(dict(cert, E_low="-9", E_high=text(E - e)))[1], "VERIFIED")

    def test_filling_counts_the_orbits(self):
        """V = 0 on the 2x2x2 grid. |k+G|^2 is 0 once, then 3/4 twice at each of the four L points: with one pair per
        cell the eight lowest levels are 0 and seven times 3/4."""
        cert = load()
        ctx.prec = 192
        cert["model"].update(V_ry={}, pairs_per_cell=1)
        model = check.Model(cert["model"])
        ks = [tuple(Fr(x) for x in k) for k in cert["kpoints"]]
        sizes = model.orbit_sizes(ks)
        self.assertEqual(sorted(sizes), [1, 1, 3, 3])
        levels = [[text(below(model.unit * check.q(n))) for n in
                   sorted(sum((x + g)**2 for x, g in zip(k, G)) for G in check.plane_waves(k, 12))[:3]] for k in ks]
        cert["lower"] = {"ecut": "12", "level_max": "3", "rho": {}, "levels": levels}
        low = check.lower_bound(cert, model, ks, sizes)[0]
        gap = fmpq(2, 8) * model.unit * fmpq(21, 4) - low
        self.assertTrue(0 < gap < arb("1e-28"))

    def test_fewer_levels_only_loosen(self):
        """Levels that are not listed are bounded by the last one listed, so nothing can be hidden."""
        cert = load()
        cert["lower"]["levels"] = [ls[:2] for ls in cert["lower"]["levels"]]
        shorter = below(proven(cert)[0])
        self.assertLess(shorter, tiny()[0])
        self.assertEqual(quiet(cert)[0], "UNKNOWN")
        self.assertEqual(quiet(dict(cert, E_low=text(shorter))), GOOD)

    def test_any_density_gives_a_lower_bound(self):
        """A wrong rho, with levels lowered to suit it: still below E_min."""
        for rho in ({}, {"1 1 1": "3", "4 0 0": "-1/7"}):
            cert = load()
            cert["lower"].update(rho=rho, level_max="-2", levels=[["-3", "-2"]] * 4)
            with self.subTest(rho=rho):
                low = below(proven(cert)[0])
                self.assertLess(low, tiny()[1])
                self.assertEqual(quiet(dict(cert, E_low=text(low))), GOOD)


class Identity(unittest.TestCase):
    def test_width_identity(self):
        """E(gamma) - [(2/n) Tr H_rho gamma - D(rho)/2] = D(rho_gamma - rho)/2. The trace is computed here entry by
        entry from the matrices of H_rho and of the projectors, not from the density. Only pi is a ball."""
        cert = load()
        ctx.prec = 256
        model = check.Model(cert["model"])
        ks = [tuple(Fr(x) for x in k) for k in cert["kpoints"]]
        sizes = model.orbit_sizes(ks)
        E, dens = check.upper_bound(cert["upper"], model, ks, sizes)
        self.assertEqual(dens[(0, 0, 0)], 2 * model.pairs)
        states = []
        for k, size, columns in zip(ks, sizes, cert["upper"]["C"]):
            waves = check.plane_waves(k, Fr(cert["upper"]["ecut"]))
            C = fmpq_mat(fmpz_mat(len(waves), model.pairs, [x for row in zip(*columns) for x in row]))
            P = C * (C.transpose() * C).inv() * C.transpose()
            self.assertEqual(P * P, P)
            self.assertEqual(sum((P[i, i] for i in range(len(waves))), fmpq(0)), model.pairs)
            states.append((k, size, waves, P))
        for rho in (cert["lower"]["rho"], {"1 1 1": "7/5", "3 1 -1": "-1/9"}):
            rho = check.coefficients(rho)
            trace = arb(0)
            for k, size, waves, P in states:
                part = arb(0)
                for i, G in enumerate(waves):
                    part += model.unit * check.q(sum((x + g)**2 for x, g in zip(k, G))) * P[i, i]
                    for j, H in enumerate(waves):
                        d = (G[0] - H[0], G[1] - H[1], G[2] - H[2])
                        if d in model.V:
                            part += model.V[d] * P[i, j]
                        if d in rho:
                            part += model.kappa * rho[d] * P[i, j] / (d[0]**2 + d[1]**2 + d[2]**2)
                trace += fmpq(2 * size, 8) * part
            diff = {G: dens.get(G, fmpq(0)) - rho.get(G, fmpq(0)) for G in set(dens) | set(rho)}
            error = E - (trace - model.half_d(rho)) - model.half_d(diff)
            self.assertTrue(error.contains(0) and abs(error) < arb("1e-60"), error)

    def test_symmetries(self):
        self.assertEqual(len(set(check.orbit((1, 2, 4)))), 12)
        self.assertEqual({len(check.orbit(G)) for G in ((1, 1, 1), (1, 1, -1), (2, -2, 0))}, {2, 6})


class Rejects(unittest.TestCase):
    def test_bounds_too_tight(self):
        low, up = tiny()
        w = (up - low) / 100
        self.assertEqual(quiet(dict(load(), E_low=text(low + w), E_high="99")), ("UNKNOWN", "VERIFIED"))
        self.assertEqual(quiet(dict(load(), E_low=text(up + w), E_high="99")), ("REFUTED", "VERIFIED"))
        self.assertEqual(quiet(dict(load(), E_low="-99", E_high=text(up - w))), ("VERIFIED", "UNKNOWN"))
        self.assertEqual(quiet(dict(load(), E_low="-99", E_high=text(low - w))), ("VERIFIED", "REFUTED"))

    def test_changed_form_factor(self):
        """A change of one shell by 1e-6 Ry, or of a by 1e-6 bohr, in either direction, moves a bound past the claim."""
        for shell in (V3, V8, V11, {"4 0 0": 1}):
            for s in (Fr(1, 10**6), -Fr(1, 10**6)):
                cert = load()
                V = cert["model"]["V_ry"]
                V.update({G: text(Fr(V.get(G, "0")) + sign * s) for G, sign in shell.items()})
                with self.subTest(shell=shell, s=s):
                    self.assertNotEqual(quiet(cert), GOOD)
        for a in ("8.000001", "7.999999"):
            cert = load()
            cert["model"]["a_bohr"] = a
            with self.subTest(a=a):
                self.assertNotEqual(quiet(cert), GOOD)

    def test_wrong_electron_number(self):
        for pairs in (3, 5):
            cert = load()
            cert["model"]["pairs_per_cell"] = pairs
            with self.subTest(pairs), self.assertRaisesRegex(ValueError, "electron number"):
                quiet(cert)
        for spoil in (lambda C: C.pop(), lambda C: C.__setitem__(3, [2 * x for x in C[0]]),
                      lambda C: C.__setitem__(3, [x - 5 * y for x, y in zip(C[0], C[1])])):
            cert = load()                   # a column left out, or dependent columns: the rank is 3
            spoil(cert["upper"]["C"][1])
            with self.assertRaisesRegex(ValueError, "electron number"):
                quiet(cert)

    def test_occupied_level_left_out(self):
        for i in range(4):
            cert = load()
            cert["lower"]["levels"][i].pop(0)
            with self.subTest(k=i):
                self.assertEqual(quiet(cert)[0], "UNKNOWN")

    def test_missing_k_point(self):
        for i in range(4):                  # dropped consistently
            cert = load()
            for part in (cert["kpoints"], cert["lower"]["levels"], cert["upper"]["C"]):
                part.pop(i)
            with self.subTest(i), self.assertRaisesRegex(ValueError, "every k-point"):
                quiet(cert)
        for part in ("lower", "upper"):
            cert = load()
            (cert["lower"]["levels"] if part == "lower" else cert["upper"]["C"]).pop()
            with self.subTest(part), self.assertRaisesRegex(ValueError, "every k-point"):
                quiet(cert)
        cert = load()                       # an equivalent point in place of another one
        cert["kpoints"][1] = ["0", "0", "2"]
        with self.assertRaisesRegex(ValueError, "same orbit"):
            quiet(cert)
        cert = load()
        cert["kpoints"][1] = ["1/4", "0", "0"]
        with self.assertRaisesRegex(ValueError, "not a k-point"):
            quiet(cert)

    def test_ecut_with_delta_not_positive(self):
        """delta = u Ecut - sum |V_eff| - level_max, just below zero."""
        cert = load()
        ctx.prec = 192
        model, rho = check.Model(cert["model"]), check.coefficients(cert["lower"]["rho"])
        s = sum((abs(model.V.get(G, 0) + model.kappa * rho.get(G, 0) / sum(x * x for x in G))
                 for G in set(model.V) | set(rho)), arb(0))
        ecut = below((s + check.q(Fr(cert["lower"]["level_max"]))) / model.unit)
        cert["lower"]["ecut"] = text(ecut)
        with self.assertRaisesRegex(check.band1.Undecided, "delta"):
            proven(cert)
        self.assertEqual(quiet(cert), ("UNKNOWN", "VERIFIED"))
        cert["lower"]["ecut"] = text(ecut + Fr(1, 2))        # delta > 0, but coarser than the levels need
        self.assertEqual(quiet(cert), ("UNKNOWN", "VERIFIED"))


class Malformed(unittest.TestCase):
    def test_malformed(self):
        def at(path, new):
            def edit(cert):
                for key in path[:-1]:
                    cert = cert[key]
                cert[path[-1]] = new
            return edit
        V, C = ("model", "V_ry"), ("upper", "C")
        edits = [at(("format",), "rhf3/2"), at(("extra",), 1), at(("precision_bits",), 10), at(("E_low",), -1.5),
                 at(("E_low",), "nan"), at(("E_low",), "5"), at(("E_high",), None), at(("model", "kind"), "lda-3d"),
                 at(("model", "lattice"), "bcc"), at(("model", "note"), "x"), at(("model", "spin_factor"), 1),
                 at(("model", "spin_factor"), 2.0), at(("model", "kinetic"), "-Laplacian/2"), at(("model", "a_bohr"), "-8"),
                 at(("model", "a_bohr"), 8.0), at(("model", "symmetry"), "none"), at(("model", "grid"), 0),
                 at(("model", "grid"), "2"), at(("model", "grid"), 3), at(("model", "pairs_per_cell"), 0),
                 at((*V, "0 0 0"), "1"), at((*V, "1 0 0"), "1"), at((*V, "1  1 3"), "1"), at((*V, "1 1"), "1"),
                 at((*V, "-1 -1 -1"), "3/5"), at((*V, "1 1 1"), 0.6), at((*V, "1 1 1"), "x"),
                 at(("lower", "rho", "0 0 0"), "8"), at(("lower", "rho", "1 1 1"), 0.1), at(("lower", "ecut"), "-1"),
                 at(("lower", "ecut"), "inf"), at(("lower", "level_max"), "0"), at(("lower", "levels", 0), ["1", "0"]),
                 at(("lower", "levels", 0), []), at(("lower", "levels", 0), [0.5]), at(("lower", "levels"), None),
                 at(("upper", "ecut"), "13"), at(("upper", "ecut"), "-1"), at((*C, 0, 0), []), at((*C, 0, 0, 0), 1.0),
                 at((*C, 0, 0, 0), "1"), at((*C, 0, 0, 0), True), at(("upper", "occ"), "1"), at(("kpoints", 0), ["0", "0"]),
                 lambda c: c.pop("lower"), lambda c: c["model"].pop("V_ry"), lambda c: c["lower"].pop("rho")]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "c.json"
            for i, edit in enumerate(edits):
                cert = load()
                edit(cert)
                path.write_text(json.dumps(cert))
                with self.subTest(i), redirect_stdout(io.StringIO()) as printed:
                    self.assertEqual(check.main([str(path)]), 1)
                    self.assertIn("MALFORMED", printed.getvalue())
            for content in ("", "[]", "{", "null"):
                path.write_text(content)
                with self.subTest(content), redirect_stdout(io.StringIO()):
                    self.assertEqual(check.main([str(path)]), 1)

    def test_exit_status(self):
        cert = load()
        bad = copy.deepcopy(cert)
        bad["E_low"] = bad["E_high"]
        with tempfile.TemporaryDirectory() as d:
            for c, want in ((cert, 0), (bad, 1)):
                path = Path(d) / "c.json"
                path.write_text(json.dumps(c))
                run = subprocess.run([sys.executable, check.__file__, str(path)], capture_output=True, cwd=os.sep)
                self.assertEqual(run.returncode, want)
        self.assertEqual(subprocess.run([sys.executable, check.__file__], capture_output=True).returncode, 1)


if __name__ == "__main__":
    unittest.main()
