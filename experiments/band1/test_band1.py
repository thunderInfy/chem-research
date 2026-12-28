# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Tests that the checker rejects what it should.

    uv run experiments/band1/test_band1.py
"""
import copy
import json
import os
import random
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import check  # noqa: E402
from flint import arb, arb_mat, fmpq, fmpq_mat  # noqa: E402

CERTS = Path(__file__).parent / "certificates"


def load(name):
    return json.loads((CERTS / f"{name}.json").read_text())


def verdicts(cert):
    checker = check.Checker(cert)
    return [checker.claim(c)[0] for c in cert["claims"]]


def shift(s, by):
    x = Fraction(s) + Fraction(by)
    return f"{x.numerator}/{x.denominator}"


class Accepts(unittest.TestCase):
    def test_small_certificates(self):
        for name in ("mathieu-q1", "mathieu-q1-ecut", "mathieu-q100", "si-ecut16", "si-ecut30"):
            with self.subTest(name):
                self.assertTrue(check.Checker(load(name)).run(out=lambda s: None))

    def test_v0_moves_everything(self):
        for name, key in (("mathieu-q1", "v0"), ("si-ecut16", "0")):
            cert = load(name)
            m = cert["model"]
            (m if key == "v0" else m["form_factors_ry"])[key] = "-3/7"
            self.assertNotIn("VERIFIED", verdicts(cert))
            for c in cert["claims"]:
                c["mu_low"], c["mu_high"] = shift(c["mu_low"], "-3/7"), shift(c["mu_high"], "-3/7")
            self.assertEqual(set(verdicts(cert)), {"VERIFIED"})


class Rejects(unittest.TestCase):
    def setUp(self):
        self.certs = [load("mathieu-q1"), load("mathieu-q100"), load("si-ecut16")]

    def each(self, change, allowed):
        for cert in self.certs:
            for c in cert["claims"]:
                bad = dict(cert, claims=[copy.deepcopy(c)], gaps=[])
                change(bad, bad["claims"][0])
                with self.subTest(claim=bad["claims"][0]):
                    self.assertIn(verdicts(bad)[0], allowed)

    def test_mu_low_too_high(self):
        # mu_low := mu_high, a true upper bound: must be refuted
        self.each(lambda cert, c: c.update(mu_low=c["mu_high"]), {"REFUTED"})

    def test_mu_high_too_low(self):
        self.each(lambda cert, c: c.update(mu_high=c["mu_low"]), {"REFUTED"})

    def test_interval_shifted_by_its_width(self):
        def move(sign):
            def f(cert, c):
                w = sign * (Fraction(c["mu_high"]) - Fraction(c["mu_low"]))
                c.update(mu_low=shift(c["mu_low"], w), mu_high=shift(c["mu_high"], w))
            return f
        self.each(move(1), {"REFUTED"})
        self.each(move(-1), {"REFUTED"})

    def test_wrong_index(self):
        # Within a degenerate level the bounds hold for several j; leaving it must fail.
        for cert in self.certs:
            boxes = {}
            for c in cert["claims"]:
                boxes.setdefault((tuple(c["k"]), c["mu_low"], c["mu_high"]), []).append(c)
            for group in boxes.values():
                js = [c["j"] for c in group]
                wrong = [max(js) + 1] + ([min(js) - 1] if min(js) > 1 else [])
                top = max(c["j"] for c in cert["claims"] if c["k"] == group[0]["k"])
                for j in wrong:
                    if j > top:
                        continue       # j = top + 1 may belong to the same level
                    bad = dict(cert, claims=[dict(group[0], j=j)], gaps=[])
                    with self.subTest(claim=bad["claims"][0]):
                        self.assertEqual(verdicts(bad), ["REFUTED"])

    def test_changed_form_factor(self):
        for name, value in (("3", "-0.22"), ("3", "0.21"), ("8", "0.05"), ("11", "0.09")):
            cert = load("si-ecut50") if name == "8" else load("si-ecut16")
            cert["model"]["form_factors_ry"][name] = value
            cert["claims"] = [c for c in cert["claims"] if c["j"] == 1 and c["k"] == ["0", "0", "0"]]
            with self.subTest(shell=name, value=value):
                self.assertEqual(verdicts(cert), ["REFUTED"])

    def test_changed_lattice_constant_and_q(self):
        cert = load("si-ecut16")
        cert["model"]["a_angstrom"] = "5.44"
        self.assertNotEqual(set(verdicts(cert)), {"VERIFIED"})
        cert = load("mathieu-q1")
        cert["model"]["q"] = "1.0000000001"
        self.assertNotIn("VERIFIED", verdicts(cert))

    def test_ecut_with_delta_not_positive(self):
        # Silicon: delta = 0.375 * 7 - 3.03 + 0.158 = -0.25 Ry at the lowest level.
        for name, ecut in (("si-ecut16", "7"), ("mathieu-q1", "1"), ("mathieu-q100", "4")):
            cert = load(name)
            c = dict(cert["claims"][0], ecut=ecut, mu_low="-1000", mu_high="1000")
            if name == "mathieu-q1":
                c["mu_low"] = "-1"      # delta = 1 - 2 + 1 = 0 exactly
            else:
                c["mu_low"] = cert["claims"][0]["mu_low"]
            bad = dict(cert, claims=[c], gaps=[])
            verdict, why, _ = check.Checker(bad).claim(c)
            with self.subTest(name):
                self.assertEqual(verdict, "UNKNOWN")
                self.assertIn("delta", why)

    def test_coarser_ecut_than_claimed(self):
        cert = load("si-ecut30")
        for c in cert["claims"]:
            c["ecut"] = "16"
        self.assertNotIn("VERIFIED", verdicts(cert))

    def test_gap(self):
        cert = load("si-ecut16")
        cert["gaps"][0]["low"] = shift(cert["gaps"][0]["low"], "1e-12")
        self.assertFalse(check.Checker(cert).run(out=lambda s: None))

    def test_malformed(self):
        def edit(**kw):
            return lambda cert: cert["claims"][0].update(kw)
        edits = [edit(j=0), edit(j=True), edit(j="1"), edit(mu_low=-1.0), edit(mu_low="nan"),
                 edit(mu_low="5"), edit(k=["0", "0"]), edit(extra=1), edit(ecut="-1"),
                 lambda c: c.update(claims=[]), lambda c: c.update(precision_bits=10),
                 lambda c: c["model"].update(kind="other"), lambda c: c["model"].update(note="x")]
        for i, e in enumerate(edits):
            cert = load("mathieu-q1")
            e(cert)
            with self.subTest(i), self.assertRaises((ValueError, KeyError, TypeError)):
                checker = check.Checker(cert)
                checker.run(out=lambda s: None)
            with self.subTest(i), tempfile.TemporaryDirectory() as d:
                path = Path(d) / "c.json"
                path.write_text(json.dumps(cert))
                with open(os.devnull, "w") as null:
                    old, sys.stdout = sys.stdout, null
                    try:
                        self.assertEqual(check.main([str(path)]), 1)
                    finally:
                        sys.stdout = old

    def test_numbers(self):
        """`exact` serves the checkers of rhf1, rhf1k, rhf3, rhf3k and rhfpsp as well."""
        good = {"0": 0, "-7": -7, "+7": 7, "007": 7, "0.25": Fraction(1, 4), "-2/6": Fraction(-1, 3), "3/010": Fraction(3, 10),
                "0/5": 0, "1e3": 1000, "-0.5e-12": Fraction(-1, 2 * 10**12), "66961216E-9": Fraction(66961216, 10**9),
                "1e-99": Fraction(1, 10**99)}
        for s, x in good.items():
            with self.subTest(s):
                self.assertEqual(check.exact(s), x)
        bad = ["1_100", "1/1_0", "1e1_0", "1\n", "\n1", " 1", "1 ", "1 /2", "1/ 2", "1/+2", "1/-2", "1/2/3", "1/2e3", "1.5/2", ".5", "5.",
               "", "-", "--1", "1e", "1e1.5", "0x10", "nan", "inf", "1,5", "\u0661", "\uff11", "1/\u0662", "1.\u0665", "\u22121",
               "1/0", "0/0", "-1/00", "1e100", "1e-100", "1e00001", "1e99999", 1, 1.0, True, None, ["1"]]
        for s in bad:
            with self.subTest(s), self.assertRaises(ValueError):
                check.exact(s)

    def test_huge_exponent_is_refused_at_once(self):
        """10**999999999 would take minutes and hundreds of megabytes, so this is a process that can be stopped."""
        code = f"import sys; sys.path.insert(0, {str(Path(check.__file__).parent)!r}); import check; check.exact('1e999999999')"
        try:
            done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=10)
        except subprocess.TimeoutExpired:
            self.fail("still computing after 10 s")
        self.assertIn("ValueError", done.stderr)

    def test_ambiguous_shell(self):
        cert = load("si-ecut16")
        cert["model"]["form_factors_ry"]["03"] = "0.5"
        with self.assertRaises(ValueError):
            check.Checker(cert)

    def test_exit_status(self):
        cert = load("mathieu-q1")
        run = lambda p: subprocess.run([sys.executable, check.__file__, p], capture_output=True).returncode
        self.assertEqual(run(str(CERTS / "mathieu-q1.json")), 0)
        cert["claims"][0]["mu_low"] = "0"
        cert["claims"][0]["mu_high"] = "1"
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "c.json"
            path.write_text(json.dumps(cert))
            self.assertEqual(run(str(path)), 1)


class Inertia(unittest.TestCase):
    def test_known_signs(self):
        """L^T D L with known signs, sizes across the block boundary."""
        rng, old = random.Random(1), check.BLOCK
        check.BLOCK = 5
        try:
            for n in (1, 4, 5, 6, 11, 17):
                d = [rng.choice((-1, 1)) * rng.randint(1, 9) for _ in range(n)]
                X = [[rng.randint(-3, 3) if i < j else int(i == j) for j in range(n)] for i in range(n)]
                A = [[sum(X[m][i] * d[m] * X[m][j] for m in range(n)) for j in range(n)] for i in range(n)]
                want = sum(x < 0 for x in d)
                self.assertEqual(check.negatives([[fmpq(x) for x in r] for r in A], fmpq_mat), want)
                self.assertEqual(check.negatives([[arb(x) for x in r] for r in A], arb_mat), want)
        finally:
            check.BLOCK = old

    def test_undecided(self):
        for A in ([[arb(0, 1e-9)]], [[arb(0), arb(1)], [arb(1), arb(0)]],
                  [[arb(1), arb(1)], [arb(1), arb(1)]]):
            with self.assertRaises(check.Undecided):
                check.negatives(A, arb_mat)


if __name__ == "__main__":
    unittest.main()
