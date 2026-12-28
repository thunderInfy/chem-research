# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5"]
# ///
"""Tests that check.py accepts what it should and rejects what it should.

    uv run experiments/rhf3k/test_rhf3k.py

Most tests use certificates/deep.json (6^3 grid, V three times that of ionic.json), because one check of ionic.json takes
minutes. The work for one k-point is a pure function of its input, so results are kept between tests. The tests in Slow need
all k-points again for every edit; tests/test_rhf3k.py leaves them out.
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

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import check  # noqa: E402
from flint import arb, ctx  # noqa: E402

CERTS = Path(__file__).parent / "certificates"
GOOD, OPEN = ("VERIFIED", "VERIFIED"), ("UNKNOWN", "UNKNOWN")
ZERO = (Fr(0),) * 3
# printed by compare.py, an independent program: Ry per cell at Ecut 26 for the grids m = 10, 12, 16, 10 shifted; last one m = 10
# at Ecut 36. The basis error, about 6e-6 between the two cutoffs, is included in the slack below
FLOAT = "-2.974985754", "-2.974985749", "-2.974985761", "-2.974985803", "-2.974991944"

_run, _trial_states, _kept = check.run, check.trial_states, {}


def key(task):
    """The input of a task. The size of the k-grid is left out: one k-point does not depend on it."""
    return repr((*task[:2], {**task[2], "grid": None}, *task[3:]))


def run(tasks, jobs):
    """check.run, but what was computed for the same input before is not computed again. Stops at the first failure too."""
    missing = [t for t in tasks if key(t) not in _kept]
    missing.sort(key=lambda t: t[0] == "kinetic")                               # most wrong claims fail at the first k
    for part, jobs in ((missing[:1], 1), (missing[1:3], 1), (missing[3:], check.JOBS)):
        _kept.update(zip(map(key, part), _run(part, jobs)))
    return [_kept[key(t)] for t in tasks]


def trial_states(model, *rest):
    name = repr((model.pairs, model.m, rest))
    if name not in _kept:
        _kept[name] = _trial_states(model, *rest)
    return _kept[name]


check.run, check.trial_states = run, trial_states


def load(name="deep"):
    return json.loads((CERTS / f"{name}.json").read_text())


def verdict(cert):
    """The verdicts and what was printed."""
    lines = []
    try:
        return check.check(cert, out=lines.append), "\n".join(lines)
    except (ValueError, KeyError, TypeError, AttributeError, IndexError, ZeroDivisionError) as e:      # as in check.main
        return ("MALFORMED",) * 2, str(e)


def text(x):
    return str(Fr(x))


def at(*path_and_new):
    *path, new = path_and_new

    def edit(cert):
        for key in path[:-1]:
            cert = cert[key]
        cert[path[-1]] = new(cert[path[-1]]) if callable(new) else new
    return edit


def plus(x):
    return lambda old: text(Fr(old) + Fr(x))


def first(cert):
    """The name of the first coefficient of rho, one with |G|^2 = 3."""
    return next(iter(cert["proof"]["rho"]))


def model(m=6, name="deep"):
    return check.rhf3.Model(check.grid_model(load(name)["model"], m))


def free(m, mu, g, small="1e-9", a="1/2"):
    """V = 0, one pair, exact levels and exact orbitals: everything is true except a gap at every k. In units of
    (2 pi/a)^2 for mu and g; a_bohr is chosen so that this is about 1 Ry."""
    raw = {**check.rhf3.FIXED, "k": "full zone", "a_bohr": "6.283185307", "pairs_per_cell": 1, "V_ry": {}}
    seen, ks = set(), []
    for n in np.ndindex(m, m, m):
        k = tuple(Fr(-int(n[i]) + int(n[(i + 1) % 3]) + int(n[(i + 2) % 3]), m) for i in range(3))
        star = {tuple((g[i] + g[j]) / 2 % 1 for i, j in ((1, 2), (0, 2), (0, 1))) for g in check.rhf3.orbit(k)}
        if not star & seen:
            seen |= star
            ks.append(min(({tuple(x + y for x, y in zip(k, G)) for G in check.rhf3.plane_waves(k, 4)}),
                          key=lambda p: (check.norm2(p, ZERO), p)))
    C, levels, gap = [], [], (Fr(0), Fr(100))
    for k in ks:
        waves = check.rhf3.plane_waves(k, 8)
        e = [check.norm2(k, G) for G in waves]
        i = min(range(len(e)), key=lambda j: e[j])
        C.append([[int(j == i) for j in range(len(e))]])
        levels.append([text(e[i] - Fr(1, 10**6))])
        gap = max(gap[0], e[i]), min(gap[1], sorted(e)[1])
    constants = {"a": a, "b": small, "eta": small}
    return gap, {"format": "rhf3k/1", "model": raw, "precision_bits": 128, "E_low": "-1", "E_high": "9", "proof": {
        "grid": m, "rho": {}, "ecut": "12", "gap": {"mu": text(mu), "g": text(g)}, "kinetic_ecut": "8", "energy": constants,
        "density": {**constants, "t": "1", "rel": small}, "vectors": {"a": a, "b": "1", "t": "1"}, "trial_ecut": "8",
        "kpoints": [[text(x) for x in k] for k in ks], "levels": levels, "C": C}}


class Accepts(unittest.TestCase):
    def test_test_crystal(self):
        """The three parts are printed and add up to the claimed width; the assumptions are printed."""
        printed = io.StringIO()
        with redirect_stdout(printed):
            self.assertEqual(check.main([CERTS / "deep.json"]), 0)
        printed = printed.getvalue()
        self.assertIn("ALL VERIFIED", printed)
        for word in ("k-grid", "density", "linear problem", "no exchange or correlation", "not a real material", "time"):
            self.assertIn(word, printed)

    def test_independent_energies(self):
        """Values of compare.py lie in the enclosure of ionic.json, and are not at its edge."""
        cert = load("ionic")
        low, high = Fr(cert["E_low"]), Fr(cert["E_high"])
        self.assertLessEqual(high - low, Fr(1, 1000))
        self.assertGreaterEqual(len(FLOAT), 2)
        for E in FLOAT:
            self.assertTrue(low + Fr(1, 10**5) < Fr(E) < high - Fr(1, 10**5))

    def test_parts_of_the_large_certificate(self):
        """The gate does not check ionic.json in full. This checks its fields, orbits and two of its k-points."""
        cert = load("ionic")
        proof = cert["proof"]
        ctx.prec = cert["precision_bits"]
        raw = check.grid_model(cert["model"], proof["grid"])
        ks = [tuple(map(Fr, k)) for k in proof["kpoints"]]
        sizes = check.rhf3.Model(raw).orbit_sizes(ks)
        self.assertEqual(sum(sizes), proof["grid"] ** 3)
        top, ts = sum(map(Fr, proof["gap"].values())), [Fr(proof["density"]["t"]), Fr(proof["vectors"]["t"])]
        for i in (0, len(ks) - 1):
            task = "k", 96, raw, proof["rho"], ks[i], Fr(proof["ecut"]), top, [Fr(proof["levels"][i][0])], ts
            self.assertIsNone(check.job(task)[0])
        wrong = [Fr(proof["levels"][-1][0]) + Fr(1, 10**6)]
        self.assertIn("not proven", check.job((*task[:7], wrong, ts))[0])


class Constants(unittest.TestCase):
    def test_c_w_against_long_sums(self):
        """c_w^2 >= kappa L(G)/|G|^2 for all G with |G|^2 <= 40, L summed in floats over |K| <= 40 (check.py: 14), and not
        above twice the largest of them; at random k and for small and large t."""
        ctx.prec = 64
        mod, unit, kappa, r = model(), float(model().unit), float(model().kappa), 40
        x = np.arange(-r - 7, r + 8)
        kinds = [np.array(np.meshgrid(*[x[(x % 2) == p]] * 3, indexing="ij")).reshape(3, -1).T for p in (0, 1)]
        K = np.concatenate(kinds)
        K = K[(K**2).sum(1) <= r * r]
        Gs = [G for G in check.rhf3.plane_waves(ZERO, 40) if any(G) and G > ZERO]
        rng = np.random.default_rng(5)
        for k, ts in ((ZERO, (Fr(1, 20), Fr(3))), (tuple(Fr(int(n), 97) for n in rng.integers(-60, 60, 3)), (Fr(1, 3), Fr(2)))):
            got = [float(c) for c in check.c_w_squared(mod, k, ts)]
            shifted = K + np.array(k, float)
            for t, c2 in zip(ts, got):
                inverse = 1 / (unit * (shifted**2).sum(1) + float(t))
                best = max(kappa * (inverse / (unit * ((shifted + G)**2).sum(1) + float(t))).sum() / np.dot(G, G)
                           for G in np.array(Gs[::3] + [(1, 1, 1), (1, 1, -1), (2, 0, 0)]))
                with self.subTest(k=k, t=t):
                    self.assertLess(best, c2)
                    self.assertLess(c2, (3 if k != ZERO or t > 1 else 20) * best)

    def test_lattice_sum_against_a_long_sum(self):
        """(14): explicit up to |n| = 12 in check.py, up to 40 here."""
        ctx.prec = 64
        x = np.arange(-40, 41)
        n = np.array(np.meshgrid(x, x, x, indexing="ij")).reshape(3, -1)
        d = np.sqrt((n**2).sum(0)[(n.sum(0) % 2 == 0) & (n**2).any(0)])
        for sigma in (0.6, 1.5, 6.0):
            long, got = np.exp(-sigma * d).sum(), float(check.shell_sum(arb(sigma)))
            with self.subTest(sigma=sigma):
                self.assertLess(long * (1 - 1e-12), got)
                self.assertLess(got, 1.5 * long)

    def test_strip_condition_at_its_edge(self):
        """The largest allowed s with s^2 + 2 s sqrt(Y) = g - rel (Y + t); (6) and (7) recomputed in floats."""
        ctx.prec = 96
        mod = model(8)
        unit = float(mod.unit)
        mu, g, a, b, t, rel = 1.5, 2.0, 0.5, 1.0, 1.0, 0.125
        Y, h2 = (g + mu + b) / a, 1.25 * unit / 64
        for rel, t in ((0.0, 0.0), (rel, t)):
            edge = np.sqrt(Y + g - rel * (Y + t)) - np.sqrt(Y)
            eta = np.sqrt(edge**2 - h2)
            args = [arb(x) for x in (mu, g, a, b)]
            with self.subTest(rel=rel):
                got = float(check.strip_sum(mod, *args, arb(eta * (1 - 1e-9)), arb(t), arb(rel)))
                with self.assertRaisesRegex(check.Undecided, "strip"):
                    check.strip_sum(mod, *args, arb(eta * (1 + 1e-9)), arb(t), arb(rel))
                h, A, M = np.sqrt(h2), a - rel, mu + b
                root = (h + np.sqrt(h2 + A * (M + eta**2 + rel * t))) / A
                size = np.hypot((mu + b + eta**2 + rel * t + h2 / A) / 2, 2 * eta * root + 2 * h * eta + rel * (root**2 + t))
                self.assertAlmostEqual(got / (size * float(check.shell_sum(arb(eta * 8 * 4)))), 1, places=6)    # a/2 = 4 bohr

    def test_free_electrons_are_never_proven(self):
        """V = 0 has no gap over the zone. For m = 1 there is one on the grid, and every claim at the grid is true."""
        gaps = 0
        for m in (1, 2, 3, 4):
            for a in ("1/100", "1/2", "99/100"):
                (lo, hi), _ = free(m, 0, 1)
                mu, g = (lo + hi) / 2, (hi - lo) / 2 * (1 - Fr(1, 10**3))      # if the gap is not empty
                gaps += g > 0
                _, cert = free(m, *((mu, g) if g > 0 else (lo + Fr(1, 100), Fr(1, 1000))), a=a)
                with self.subTest(m=m, a=a):
                    result, printed = verdict(cert)
                    self.assertEqual(result, OPEN)
                    self.assertIn("strip" if g > 0 else "level 2 ", printed)
        self.assertGreaterEqual(gaps, 3)


class Rejects(unittest.TestCase):
    def test_bounds_too_tight(self):
        cert = load()
        low, high = Fr(cert["E_low"]), Fr(cert["E_high"])
        w = (high - low) / 1000
        self.assertEqual(verdict(dict(cert, E_low=text(low + w)))[0], ("UNKNOWN", "VERIFIED"))
        self.assertEqual(verdict(dict(cert, E_high=text(high - w)))[0], ("VERIFIED", "UNKNOWN"))
        self.assertEqual(verdict(dict(cert, E_low=text(high + w), E_high="0"))[0], ("REFUTED", "VERIFIED"))
        self.assertEqual(verdict(dict(cert, E_low="-99", E_high=text(low - w)))[0], ("VERIFIED", "REFUTED"))

    def refuse(self, edits, word=None):
        for what, edit in edits.items():
            cert = load()
            edit(cert)
            with self.subTest(what):
                result, printed = verdict(cert)
                self.assertNotEqual(result, GOOD)
                if word:
                    self.assertIn(word, printed)

    def test_altered_model(self):
        self.refuse({"V down": at("model", "V_ry", "2 0 0", plus("-1e-6")),
                     "a": at("model", "a_bohr", plus("1e-6")), "pairs": at("model", "pairs_per_cell", 2),
                     "new V": at("model", "V_ry", "2 2 0", "-1e-5")})

    def test_altered_proof(self):
        """Every field of the proof, changed in the direction in which it could cheat."""
        p = "proof"
        swap = lambda c: c[p]["C"].__setitem__(slice(0, 2), c[p]["C"][1::-1])
        self.refuse({
            "grid": at(p, "grid", 7), "finer grid claimed": at(p, "grid", 12), "ecut": at(p, "ecut", "20"),
            "rho": lambda c: at(p, "rho", first(c), plus("-1e-3"))(c),
            "energy a": at(p, "energy", "a", plus("0.01")), "energy eta up": at(p, "energy", "eta", plus("1e-3")),
            "energy eta down": at(p, "energy", "eta", plus("-1e-3")),
            "density a": at(p, "density", "a", plus("0.01")), "density eta up": at(p, "density", "eta", plus("1e-3")),
            "density eta down": at(p, "density", "eta", plus("-1e-3")), "rel up": at(p, "density", "rel", plus("1e-3")),
            "rel down": at(p, "density", "rel", plus("-1e-3")), "vectors a": at(p, "vectors", "a", plus("0.01")),
            "level up": at(p, "levels", 3, 0, plus("1e-6")), "level down": at(p, "levels", 3, 0, plus("-1e-4")),
            "trial cutoff": at(p, "trial_ecut", "33"), "trial states swapped": swap,
            "k-points swapped": lambda c: c[p]["kpoints"].reverse()})

    @staticmethod
    def raise_top(x):
        """mu + g up by x. The claims for level 1 are weakened, so that only the one for level 2 can fail."""
        def edit(cert):
            at("proof", "gap", "mu", plus(x))(cert)
            for levels in cert["proof"]["levels"]:
                levels[0] = text(Fr(levels[0]) - Fr(1, 2))
        return edit

    def test_gap_claimed_too_large(self):
        self.refuse({"g": at("proof", "gap", "g", plus("0.01")), "mu down": at("proof", "gap", "mu", plus("-0.01"))}, "gap")
        self.refuse({"mu up": self.raise_top("0.3")}, "level 2")

    def test_b_too_small(self):
        """b is within 0.01 Ry of the smallest value the checker accepts."""
        for part in ("energy", "vectors"):
            self.refuse({part: at("proof", part, "b", plus("-0.01"))}, "kinetic bound")
        self.refuse({"b = 0": at("proof", "energy", "b", "0")})

    def test_kpoints(self):
        """A k-point left out, listed twice, replaced by one of another orbit, and one that is not on the grid."""
        def remove(c, extra=()):
            for name in ("kpoints", "levels", "C"):
                x = c["proof"][name].pop(5)
                c["proof"][name] += [x] * len(extra)

        def double(c):
            for name in ("kpoints", "levels", "C"):
                c["proof"][name].append(c["proof"][name][5])
        self.refuse({"missing": remove}, "every k-point")
        self.refuse({"double": double}, "same orbit")
        self.refuse({"replaced": lambda c: at("proof", "kpoints", 5, c["proof"]["kpoints"][6])(c)}, "same orbit")
        self.refuse({"off the grid": at("proof", "kpoints", 5, 0, plus("1/7"))}, "not a k-point")

    def test_wrong_trial_state(self):
        """A little of another wave is a slightly worse state: a true but larger upper bound. A different state has no gap."""
        def mix(c):
            c["proof"]["C"][3][0][0] += 100

        def other(c):
            x = c["proof"]["C"][3][0]
            c["proof"]["C"][3][0] = [int(i == 0) for i in range(len(x))]
        cert = load()
        mix(cert)
        self.assertEqual(verdict(cert)[0], ("VERIFIED", "UNKNOWN"))
        self.refuse({"other": other}, "gap")
        self.refuse({"zero": lambda c: at("proof", "C", 3, 0, [0] * len(c["proof"]["C"][3][0]))(c)})

    def test_density_without_the_symmetry(self):
        """Different values on two members of one orbit cannot be written down."""
        def split(c):
            G = first(c).split(" ")
            c["proof"]["rho"][" ".join(str(-int(x)) for x in G)] = c["proof"]["rho"][first(c)]
        self.refuse({"split": split}, "one symmetry orbit")

    def test_grid_too_coarse(self):
        """The certificate thinned to m = 2 and m = 3: all claims at the points stay true. At m = 2 there is no strip, at
        m = 3 only a very thin one."""
        for m in (2, 3):
            cert, keep, seen = load(), [], set()
            for i, k in enumerate(cert["proof"]["kpoints"]):
                k = tuple(map(Fr, k))
                if all(((k[a] + k[b]) / 2 * m).denominator == 1 for a, b in ((1, 2), (0, 2), (0, 1))):
                    keep.append(i)
            for name in ("kpoints", "levels", "C"):
                cert["proof"][name] = [cert["proof"][name][i] for i in keep]
            cert["proof"]["grid"] = m
            for eta in (cert["proof"]["energy"]["eta"], "1e-3"):
                cert["proof"]["energy"]["eta"] = cert["proof"]["density"]["eta"] = eta
                with self.subTest(m=m, eta=eta):
                    result, printed = verdict(dict(cert, E_low="-99", E_high="99"))
                    self.assertEqual(result, OPEN)
                    if m == 2:
                        self.assertIn("strip", printed)

    def test_malformed(self):
        p = "proof"
        edits = [at("format", "rhf3/1"), at("extra", 1), at("precision_bits", 10), at("E_low", -1.5), at("E_low", "nan"),
                 at("E_low", "5"), at("model", "k", "grid"), at("model", "grid", 6), at("model", "V_ry", "0 0 0", "1"),
                 at("model", "V_ry", "1 0 0", "1"), at("model", "symmetry", "none"), at("model", "pairs_per_cell", 0),
                 at(p, "extra", 1), at(p, "grid", "6"), at(p, "grid", 0), at(p, "ecut", "-1"), at(p, "rho", "0 0 0", "2"),
                 at(p, "gap", "g", "0"), at(p, "gap", {"mu": "0"}), at(p, "energy", "a", "1"), at(p, "energy", "a", "0"),
                 at(p, "energy", "eta", "0"), at(p, "energy", "t", "1"), at(p, "density", "rel", "0"), at(p, "density", "t", "-1"),
                 at(p, "vectors", "b", 0.5), at(p, "levels", 0, []), at(p, "levels", 0, 0, "-1"), at(p, "C", 0, []),
                 at(p, "C", 0, 0, [1]), at(p, "C", 0, 0, 0, 1.0), at(p, "kpoints", None), lambda c: c.pop(p),
                 lambda c: c["model"].pop("k"), lambda c: c[p].pop("gap"), lambda c: c[p]["levels"].pop()]
        for i, edit in enumerate(edits):
            cert = load()
            edit(cert)
            with self.subTest(i):
                self.assertEqual(verdict(cert)[0][0], "MALFORMED")

    def test_exit_status(self):
        """Without a certificate, and with one that fails."""
        cert = load()
        cert["proof"]["C"].pop()
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "c.json"
            path.write_text(json.dumps(cert))
            for args in ([], [path]):
                run = subprocess.run([sys.executable, check.__file__, *map(str, args)], capture_output=True)
                self.assertEqual(run.returncode, 1)


class Slow(unittest.TestCase):
    refuse = Rejects.refuse

    """Edits after which every k-point passes, but the bounds no longer follow or the last k-point fails."""
    def test_true_at_every_k(self):
        p = "proof"
        self.refuse({"V up": at("model", "V_ry", "1 1 1", plus("1e-6")), "density t": at(p, "density", "t", plus("0.1")),
                     "vectors t": at(p, "vectors", "t", plus("0.1")), "rho up": lambda c: at(p, "rho", first(c), plus("1e-5"))(c)})

    def test_gap_a_little_too_large(self):
        self.refuse({"mu up": Rejects.raise_top("0.02")}, "level 2")


if __name__ == "__main__":
    unittest.main()
