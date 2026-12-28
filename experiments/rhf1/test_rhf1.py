# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Tests that check.py accepts what it should and rejects what it should.

    uv run experiments/rhf1/test_rhf1.py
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
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import check  # noqa: E402
from flint import ctx, fmpq, fmpq_mat  # noqa: E402

CERTS = Path(__file__).parent / "certificates"
NAMES = ("insulator", "strong", "metal", "pinned")
GOOD = ("VERIFIED", "VERIFIED")


def load(name):
    return json.loads((CERTS / f"{name}.json").read_text())


def quiet(cert):
    return check.check(cert, out=lambda s: None)


def text(x):
    x = Fr(x)
    return f"{x.numerator}/{x.denominator}"


def value(x):
    return Fr(int(x.p), int(x.q))


def bounds(cert):
    """The proven lower and upper bound themselves, as exact fractions."""
    ctx.prec = cert["precision_bits"]
    model = check.Model(cert["model"])
    return value(check.lower_bound(model, cert["lower"])[0]), value(check.upper_bound(model, cert["upper"])[0])


def free(E_low, E_high, n=4, shift="0", pairs=1, rho=None):
    """V = 0, uniform density. The levels are (k+G)^2, so E_min is known exactly."""
    ks, lower, upper = [Fr(shift) + Fr(i, n) for i in range(n)], [], []
    every = sorted((((k + G) ** 2, i, G) for i, k in enumerate(ks) for G in range(-9, 10)))
    taken = every[:pairs * n]
    for i, k in enumerate(ks):
        mine = sorted((k + G) ** 2 for G in range(-9, 10))
        lower.append([text(x - Fr(1, 10**40)) for x in mine[:pairs + 1]])
        Gs = [G for _, j, G in taken if j == i]
        C = [["1" if a == G else "0" for G in Gs] for a in range(-9, 10)] if Gs else []
        upper.append([{"weight": "1", "first_G": -9, "C": C}])
    model = {"kind": "rhf-1d", "cell_length": "2*pi", "kinetic": "-d^2/dx^2", "spin_factor": 2,
             "grid": {"n": n, "shift": shift}, "pairs_per_cell": pairs, "V": {}, "kappa": "1"}
    return {"format": "rhf1/1", "model": model, "precision_bits": 192, "E_low": text(E_low), "E_high": text(E_high),
            "lower": {"ecut": "100", "rho": rho or {}, "levels": lower}, "upper": upper}


class Accepts(unittest.TestCase):
    def test_certificates(self):
        for name in NAMES:
            with self.subTest(name):
                self.assertEqual(quiet(load(name)), GOOD)

    def test_free_electrons(self):
        """The exact answer (2/n) sum of the lowest n*N values of (k+G)^2. Both cases are degenerate at the
        Fermi level, and in the second the number of occupied states differs between k-points."""
        tiny = Fr(1, 10**30)
        for n, shift, pairs in ((4, "0", 1), (4, "1/8", 2), (3, "1/3", 1), (1, "0", 2), (2, "0", 1), (2, "0", 2)):
            levels = sorted((Fr(shift) + Fr(i, n) + G) ** 2 for i in range(n) for G in range(-9, 10))
            E = Fr(2, n) * sum(levels[:n * pairs])
            with self.subTest(n=n, shift=shift, pairs=pairs):
                args = {"n": n, "shift": shift, "pairs": pairs}
                self.assertEqual(quiet(free(E - tiny, E, **args)), GOOD)
                self.assertEqual(quiet(free(E + tiny, E + 1, **args)), ("REFUTED", "VERIFIED"))
                self.assertNotEqual(quiet(free(E - 1, E - tiny, **args))[1], "VERIFIED")

    def test_fewer_levels_only_loosen(self):
        """Levels that are not listed are bounded by the last one listed, so nothing can be hidden."""
        cert = load("insulator")
        low, up = bounds(cert)
        cert["lower"]["levels"] = [ls[:1] for ls in cert["lower"]["levels"]]
        shorter = bounds(cert)[0]
        self.assertLess(shorter, low)
        self.assertEqual(quiet(cert)[0], "UNKNOWN")
        self.assertEqual(quiet(dict(cert, E_low=text(shorter))), GOOD)

    def test_any_density_gives_a_lower_bound(self):
        """Wrong rho, levels made for it by lowering: still below E_min, never above."""
        up = bounds(load("insulator"))[1]
        for rho in ({}, {"1": "3"}, {"1": "-1", "2": "1"}, {"5": "1/3"}):
            cert = load("insulator")
            cert["lower"].update(rho=rho, levels=[["-3/2", "-1"], ["-3/2", "-1"], ["-3/2", "-1"], ["-3/2", "-1"]])
            with self.subTest(rho=rho):
                low = bounds(cert)[0]
                self.assertLess(low, up)
                self.assertEqual(quiet(dict(cert, E_low=text(low))), GOOD)


class Identity(unittest.TestCase):
    def test_width_identity(self):
        """E(gamma) - [(2/n) Tr H_rho gamma - D(rho)/2] = D(rho_gamma - rho)/2 exactly. Tr H_rho gamma is computed here
        from the matrix of H_rho, not from the density; every rational operation is exact."""
        for name in NAMES:
            cert = load(name)
            for rho in (cert["lower"]["rho"], {}, {"1": "7/5", "3": "-1/9"}):
                model = check.Model(cert["model"])
                E, dens = check.upper_bound(model, cert["upper"])
                rho = check.coefficients(rho)
                trace = fmpq(0)
                for k, parts in zip(model.k, cert["upper"]):
                    for p in parts:
                        size, rank = len(p["C"]), len(p["C"][0])
                        q = lambda x: fmpq(Fr(x).numerator, Fr(x).denominator)
                        C = fmpq_mat(size, rank, [q(x) for row in p["C"] for x in row])
                        v = lambda d: model.V.get(d, 0) + model.kappa * rho.get(d, 0) / (d * d)
                        H = fmpq_mat(size, size, [q((k + p["first_G"] + a) ** 2) if a == b else fmpq(0) + v(abs(a - b))
                                                  for a in range(size) for b in range(size)])
                        P = check.projector(C)
                        self.assertEqual(P * P, P)
                        self.assertEqual(P.transpose(), P)
                        HP = H * P
                        trace += q(p["weight"]) * sum((HP[a, a] for a in range(size)), fmpq(0))
                diff = {G: dens.get(G, fmpq(0)) - rho.get(G, fmpq(0)) for G in set(dens) | set(rho)}
                with self.subTest(name):
                    self.assertEqual(E - (fmpq(2, model.n) * trace - model.half_d(rho)), model.half_d(diff))


class Rejects(unittest.TestCase):
    def test_e_low_too_high(self):
        for name in NAMES:
            cert = load(name)
            low, up = bounds(cert)
            w = Fr(cert["E_high"]) - Fr(cert["E_low"])
            with self.subTest(name):
                self.assertEqual(quiet(dict(cert, E_low=text(low + w / 100), E_high="99"))[0], "UNKNOWN")
                self.assertEqual(quiet(dict(cert, E_low=text(up + w / 100), E_high="99"))[0], "REFUTED")

    def test_e_high_too_low(self):
        for name in NAMES:
            cert = load(name)
            low, up = bounds(cert)
            w = Fr(cert["E_high"]) - Fr(cert["E_low"])
            with self.subTest(name):
                self.assertEqual(quiet(dict(cert, E_low="-99", E_high=text(up - w / 100)))[1], "UNKNOWN")
                self.assertEqual(quiet(dict(cert, E_low="-99", E_high=text(low - w / 100)))[1], "REFUTED")

    def test_changed_model(self):
        """A small change of V_G, kappa or the grid moves E_min out of the interval, in either direction."""
        edits = {"V1": lambda m, s: m["V"].update({"1": text(Fr(m["V"].get("1", "0")) + s)}),
                 "V2": lambda m, s: m["V"].update({"2": text(Fr(m["V"]["2"]) + s)}),
                 "V3": lambda m, s: m["V"].update({"3": text(s)}),
                 "kappa": lambda m, s: m.update(kappa=text(Fr(m["kappa"]) + s)),
                 "shift": lambda m, s: m["grid"].update(shift=text(s))}
        for name in NAMES:
            for what, edit in edits.items():
                for s in (Fr(1, 10**6), -Fr(1, 10**6)):
                    cert = load(name)
                    edit(cert["model"], s)
                    with self.subTest(name, what=what, s=s):
                        self.assertNotEqual(quiet(cert), GOOD)

    def test_wrong_electron_number(self):
        for name in NAMES:
            cert = load(name)
            cert["model"]["pairs_per_cell"] = 2
            with self.subTest(name), self.assertRaisesRegex(ValueError, "electron number"):
                quiet(cert)
        cert = load("pinned")               # fractional occupations that do not add up
        cert["upper"][2] = cert["upper"][2][:1]
        with self.assertRaisesRegex(ValueError, "sum to 1"):
            quiet(cert)

    def test_occupied_level_left_out(self):
        """Dropping the lowest level at one k and listing the next as the first."""
        for name in NAMES:
            for i in range(4):
                cert = load(name)
                ls = cert["lower"]["levels"][i]
                if Fr(ls[1]) - Fr(ls[0]) < Fr(1, 10**12):
                    continue                # a degenerate pair: the same number, so nothing is claimed that is false
                cert["lower"]["levels"][i] = ls[1:]
                with self.subTest(name, k=i):
                    self.assertEqual(quiet(cert)[0], "UNKNOWN")
        cert = load("insulator")            # an occupied state left out of the trial state
        cert["upper"][1][0]["C"] = []
        with self.assertRaisesRegex(ValueError, "electron number"):
            quiet(cert)

    def test_missing_k_point(self):
        for part in ("levels", "upper"):
            cert = load("insulator")
            (cert["lower"]["levels"] if part == "levels" else cert["upper"]).pop()
            with self.subTest(part), self.assertRaisesRegex(ValueError, "every k-point"):
                quiet(cert)
        cert = load("insulator")
        cert["lower"]["levels"][2] = []
        with self.assertRaisesRegex(ValueError, "every k-point"):
            quiet(cert)
        cert = load("insulator")            # dropped consistently: a different model, so other bounds
        cert["model"]["grid"]["n"] = 3
        cert["lower"]["levels"].pop()
        cert["upper"].pop()
        self.assertNotEqual(quiet(cert), GOOD)

    def test_ecut_with_delta_not_positive(self):
        for name in NAMES:
            cert = load(name)
            model, rho = check.Model(cert["model"]), check.coefficients(cert["lower"]["rho"])
            v = [model.V.get(G, 0) + model.kappa * rho.get(G, 0) / (G * G) for G in set(model.V) | set(rho)]
            # delta = Ecut - 2 sum |V_eff| - mu, just below 0 at the lowest level at k = 0
            ecut = value(2 * sum(abs(x) for x in v)) + Fr(cert["lower"]["levels"][0][0]) - Fr(1, 10**20)
            self.assertGreater(ecut, 0)
            cert["lower"]["ecut"] = text(ecut)
            with self.subTest(name):
                with self.assertRaisesRegex(check.band1.Undecided, "delta"):
                    check.lower_bound(model, cert["lower"])
                self.assertEqual(quiet(cert), ("UNKNOWN", "VERIFIED"))
        cert = free(-1, 1)                  # delta = Ecut - mu = 0 exactly
        cert["lower"].update(ecut="1/4", levels=[["1/4"]] * 4)
        self.assertEqual(quiet(cert)[0], "UNKNOWN")

    def test_coarser_ecut_than_claimed(self):
        for name in NAMES:
            cert = load(name)
            cert["lower"]["ecut"] = "64"
            with self.subTest(name):
                self.assertEqual(quiet(cert)[0], "UNKNOWN")

    def test_malformed(self):
        def at(path, new):
            def edit(cert):
                for key in path[:-1]:
                    cert = cert[key]
                cert[path[-1]] = new
            return edit
        C = ("upper", 0, 0, "C")
        edits = [at(("format",), "rhf1/2"), at(("extra",), 1), at(("precision_bits",), 10), at(("E_low",), -1.5),
                 at(("E_low",), "nan"), at(("E_low",), "5"), at(("E_high",), None), at(("model", "kappa"), "-1/4"),
                 at(("model", "kappa"), 0.25), at(("model", "kind"), "lda-1d"), at(("model", "note"), "x"),
                 at(("model", "spin_factor"), 1), at(("model", "spin_factor"), True), at(("model", "kinetic"), "-d^2/dx^2/2"),
                 at(("model", "grid", "n"), 0), at(("model", "grid", "n"), "4"), at(("model", "grid", "n"), True),
                 at(("model", "pairs_per_cell"), 0), at(("model", "V", "0"), "1"), at(("model", "V", "-1"), "1"),
                 at(("model", "V", "01"), "1"), at(("model", "V", "1"), "x"), at(("lower", "rho", "0"), "2"),
                 at(("lower", "rho", "1"), 0.1), at(("lower", "ecut"), "-1"), at(("lower", "ecut"), "inf"),
                 at(("lower", "levels", 0), ["1", "0"]), at(("lower", "levels", 0), [0.5]), at(("lower", "levels"), None),
                 at(("upper", 0, 0, "weight"), "2"), at(("upper", 0, 0, "weight"), "1/2"), at(("upper", 0, 0, "first_G"), "0"),
                 at((*C, 0), []), at((*C, 0), ["1", "1"]), at((*C, 0), [1.0]), at(("upper", 0, 0, "occ"), "1"),
                 at(C, [["0"], ["0"]]), at(C, [["1", "1"], ["1", "1"]]), at(C, [["1", "1"]]),
                 lambda c: c.pop("lower"), lambda c: c["model"].pop("V"), lambda c: c["lower"].pop("rho")]
        # weights below 0 that still sum to 1, with the right trace
        part = load("insulator")["upper"][0][0]
        edits.append(at(("upper", 0), [dict(part, weight="2"), dict(part, weight="-1")]))
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "c.json"
            for i, edit in enumerate(edits):
                cert = load("insulator")
                edit(cert)
                path.write_text(json.dumps(cert))
                with self.subTest(i), redirect_stdout(io.StringIO()) as printed:
                    self.assertEqual(check.main([str(path)]), 1)
                    self.assertIn("MALFORMED", printed.getvalue())
            for i, raw in enumerate(("", "[]", "{", "null")):
                path.write_text(raw)
                with self.subTest(raw), redirect_stdout(io.StringIO()):
                    self.assertEqual(check.main([str(path)]), 1)

    def test_exit_status(self):
        cert = load("insulator")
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
