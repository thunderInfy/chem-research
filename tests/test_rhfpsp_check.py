"""Tests of experiments/rhfpsp/check.py on a small model: a soft, deep pseudopotential, for which a few waves and a coarse grid are enough.

The energy is compared with a self-consistent calculation written here, by dense diagonalisation. What the checker proves is an interval;
the float energy must lie in it, a claim around it is VERIFIED, and a false claim never is."""
import ast
import copy
import importlib.util
import json
import os
import shutil
from fractions import Fraction as Fr
from itertools import permutations, product
from pathlib import Path

import numpy as np
import pytest
from plain_imports import PlainImports
from scipy.integrate import quad
from scipy.special import erfc

pytestmark = pytest.mark.xdist_group("rhfpsp check")            # one process: the tests share a complete run of the checker
HERE = Path(__file__).parents[1] / "experiments" / "rhfpsp"


def load(name):
    spec = importlib.util.spec_from_file_location(f"rhfpsp_{name}_under_test", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


with PlainImports():  # they import check.py of experiments/rhf3k
    q, make = load("check"), load("make")
q.rhf3k.RADIUS = 7           # shorter explicit sums in c_w, for speed: any value >= 7 is valid
A = 7.4
UNIT, KAPPA = (2 * np.pi / A)**2, 8 / (np.pi * A)
PSP = {"Z": "12", "r": "0.8", "C1": "-0.5", "C2": "0.1"}                   # nothing real: one pair in a deep, soft well, so the gap is wide
M, G2, WAVES = 8, 48, 40
OPS = [np.array([[s[i] * (p[i] == j) for j in range(3)] for i in range(3)]) for p in permutations(range(3)) for s in product((1, -1), repeat=3)]


# --- the same model in floats, with nothing from the checker --------------------------------------------------------------------

def v_float(n2, psp=PSP):
    """V_G in Ry from a numerical radial transform of V(r)."""
    Z, r0, C1, C2 = (float(psp[x]) for x in ("Z", "r", "C1", "C2"))
    K = (UNIT * n2)**0.5
    f = quad(lambda r: 4 * np.pi * r * np.sin(K * r) / K * (Z / r * erfc(r / (2**0.5 * r0)) + np.exp(-(r / r0)**2 / 2) * (C1 + C2 * (r / r0)**2)),
             0, 12 * r0, epsabs=1e-13, limit=400)[0]
    return 2 * (f - 4 * np.pi * Z / K**2) / (A**3 / 4)


TRIPLES = np.array([G for G in product(range(-9, 10), repeat=3) if (G[0] - G[1]) % 2 == (G[1] - G[2]) % 2 == 0])


def lattice(cut, k=(0, 0, 0)):
    return TRIPLES[((TRIPLES + np.array(k))**2).sum(1) <= cut]


class Floats:
    """Self-consistent field on the m^3 grid: rho as a table over G, symmetrised over the 48 operations."""

    def __init__(self, m, cut=WAVES):
        self.m, self.cut, self.G = m, cut, lattice(G2)
        self.n2 = (self.G**2).sum(1)
        v = {n: v_float(n) for n in set(self.n2.tolist()) - {0}}
        self.v = np.array([v.get(n, 0.0) for n in self.n2.tolist()])
        points = {}
        for n in product(range(m), repeat=3):                                 # k = sum n_i b_i/m, with b_1 = (-1, 1, 1), ...
            points[n] = np.array([-n[0] + n[1] + n[2], n[0] - n[1] + n[2], n[0] + n[1] - n[2]])
        self.orbits, seen = [], set()
        for n, j in points.items():
            if n not in seen:
                images = {tuple(int(x) for x in np.array([(i[1] + i[2]) // 2, (i[0] + i[2]) // 2, (i[0] + i[1]) // 2]) % m)
                          for i in (R @ j for R in OPS)}
                seen |= images
                self.orbits.append((j / m, len(images)))
        self.rho = np.zeros(len(self.G))

    def table(self, x):
        T = np.zeros((32,) * 3)
        T[tuple(self.G.T)] = x
        return T

    def levels(self, k, kinetic=1.0):
        G = lattice(self.cut, k)
        d = G[:, None] - G[None]
        W = self.table(self.v + KAPPA * self.rho / np.maximum(self.n2, 1))
        H = W[tuple(np.moveaxis(d, 2, 0))] + np.diag(kinetic * UNIT * ((G + np.array(k))**2).sum(1))
        return G, *np.linalg.eigh(H)

    def step(self):
        new, first, second = np.zeros((32,) * 3), [], []                       # 32 > 4 * 7: the product of two states does not wrap
        for k, size in self.orbits:
            G, e, U = self.levels(k)
            x = np.zeros((32,) * 3)
            x[tuple(G.T)] = U[:, 0]
            new += 2 * size / self.m**3 * 32**3 * np.fft.fftn(abs(np.fft.ifftn(x))**2).real
            first.append(e[0]), second.append(e[1])
        new = sum(new[tuple((self.G @ R).T)] for R in OPS) / 48
        new[self.n2 == 0] = 0
        sizes = [size for _, size in self.orbits]
        return new, np.array(first), np.array(second), 2 * np.dot(first, sizes) / self.m**3

    def run(self, steps=8):
        for _ in range(steps):
            new, first, second, band = self.step()
            old, self.rho = self.rho, new
        self.change = self.hartree(new - old)
        self.energy = band - self.hartree(old) + self.change                  # the energy of the state with density new, to second order
        self.top, self.bottom = first.max(), second.min()
        return self

    def hartree(self, rho):
        return KAPPA / 2 * (rho**2 / np.maximum(self.n2, 1)).sum()


# --- the certificate of the small model, and one complete run ---------------------------------------------------------------------

@pytest.fixture(scope="module")
def floats():
    return Floats(M).run()


@pytest.fixture(scope="module")
def draft(floats):
    rho = {tuple(G): round(x * 2**48) for G, x in zip(floats.G.tolist(), floats.rho) if G == sorted(map(abs, G), reverse=True) and any(G)}
    b = 0.03 - floats.levels((0, 0, 0), 0.5)[1][0]
    model = {"kind": "rhf-3d", "lattice": "fcc", "k": "full zone", "a_bohr": str(A), "pairs_per_cell": 1, "pseudopotential": PSP}
    return make.certificate(model, rho, M, [("0.5", f"{b:.3f}", 30, 90)], f"{floats.bottom - 0.03:.3f}", f"{floats.top + 0.02:.3f}",
                            {"c": 4, "E": 30, "F": 90}, WAVES, G2, 300)


@pytest.fixture(scope="module")
def full(draft, tmp_path_factory):
    """(log, verdicts, enclosure, output) of an uninterrupted run."""
    path, out = tmp_path_factory.mktemp("full") / "log", []
    return path, *q.check(draft, path, jobs=0, out=out.append), out


def rerun(cert, log):
    """The same with an existing log, and how many results had to be computed."""
    calls, real = [], q.job
    q.job = lambda task: calls.append(task) or real(task)
    try:
        return *q.check(cert, log, jobs=0, out=lambda s: None), len(calls)
    finally:
        q.job = real


@pytest.fixture
def log(full, tmp_path):
    return shutil.copy(full[0], tmp_path / "log")


@pytest.fixture(scope="module")
def parts(draft, full):
    """What `enclosure` takes: the parsed certificate, the potential, the orbits and their results."""
    p, listed, log = q.parse(draft), q.orbits(M), q.Log(full[0], q.key(draft))
    log.file.close()
    return p, q.kpoint.Potential(p.rho, p.a, p.psp, p.g2, p.far), listed, [log.get("k", list(j))["out"] for j, _ in listed]


def changed(cert, value, *path):
    cert = copy.deepcopy(cert)
    *path, last = path
    x = cert
    for name in path:
        x = x[name]
    x[last] = value
    return cert


# --- the full run for helium ------------------------------------------------------------------------------------------------------

HELIUM_KEY = "3ac72387c08e08d8ca508e93620fc80e4bdbbe6c798e77d1a7c1a54f2e569cdc"       # in every line of the log of the full run


def test_the_full_run_belongs_to_the_certificate_and_the_sources():
    fresh = load("check")                                                  # not q: its shorter c_w sums change the hash
    cert = json.loads((HERE / "certificates" / "helium-40.json").read_text())
    assert fresh.parse(cert).claim == (Fr("-1.40586310"), Fr("-1.40535577")), "the claim is not the enclosure that the full run printed"
    assert fresh.key(cert) == HELIUM_KEY, (
        "helium-40.json or a source file in check.SOURCES has changed since the full run, so its log and the enclosure in "
        "notes/rhf-local-psp.md no longer belong to them. Revert the change, or run `check.py run` for helium-40.json again with a new log "
        "(about 3 CPU-hours) and then update the claim, the note, the README and HELIUM_KEY. Do not change HELIUM_KEY alone.")


# --- the energy -------------------------------------------------------------------------------------------------------------------

def test_draft_gives_an_enclosure_around_the_float_energy(floats, full):
    _, verdicts, (low, up), _ = full
    assert verdicts == ("DRAFT", "DRAFT") and floats.change < 1e-8
    assert low < floats.energy < up and floats.energy - low < 0.05         # the upper bound is loose here: 2 B is large on so coarse a grid


def test_claims(floats, draft, full, log):
    _, _, (low, up), _ = full

    def verdicts(E_low, E_high):
        out = rerun({**draft, "E_low": str(E_low), "E_high": str(E_high)}, log)
        assert out[2] == 0                                                 # a claim is not in the hash
        return out[0]
    E = Fr(float(floats.energy))
    assert verdicts(q.decimal(low), q.decimal(up, up=True)) == ("VERIFIED", "VERIFIED")
    assert verdicts(E + Fr(1, 100), up + 1) == ("UNKNOWN", "VERIFIED")
    assert verdicts(low - 1, E - Fr(1, 100)) == ("VERIFIED", "UNKNOWN")
    assert verdicts(up + 1, up + 2) == ("REFUTED", "VERIFIED")
    assert verdicts(low - 2, low - 1) == ("VERIFIED", "REFUTED")


def test_tail_of_the_potential_counts(draft, full, parts, log):
    p, pot, listed, results = parts
    low, up, *_ = q.enclosure(p, pot, listed, results)
    without = copy.copy(pot)
    without.tau = q.arb(0)
    low0, up0, *_ = q.enclosure(p, without, listed, results)
    tau = float(pot.tau)
    assert float(low0 - low) == pytest.approx(2 * tau) and float(up - up0) == pytest.approx(2 * tau)
    n2, count = np.unique((TRIPLES**2).sum(1), return_counts=True)         # the coefficients left out, as far as |G|^2 = 81
    beyond = sum(abs(v_float(n)) * c for n, c in zip(n2.tolist(), count) if G2 < n <= 81)
    assert 0 < beyond < tau
    claim = {**draft, "E_low": str(low0), "E_high": str(up0)}
    assert rerun(claim, log)[0] == ("UNKNOWN", "UNKNOWN")
    with pytest.raises(ValueError):
        q.parse(changed(draft, G2 - 1, "proof", "far"))
    cut = copy.deepcopy(draft)
    del cut["proof"]["far"]
    with pytest.raises(ValueError):
        q.parse(cut)


def test_terms_against_floats(floats, parts):
    """Every number in (11)' from the float states and from formulas written out again here."""
    p, pot, listed, results = parts
    low, up, terms, x = q.enclosure(p, pot, listed, results)
    x, terms = ({name: float(y) for name, y in d.items()} for d in (x, terms))
    new, _, _, band = floats.step()
    assert x["2<l>"] - 1e-7 < band < x["2<u>"] + 1e-7 and x["2<u>"] - x["2<l>"] < 2e-3
    assert x["D(rho,rho)/2"] == pytest.approx(floats.hartree(floats.rho), rel=1e-7)
    n2 = (np.stack(np.meshgrid(*[np.fft.fftfreq(32, 1 / 32)] * 3, indexing="ij"))**2).sum(0)
    far = 0
    for k, size in floats.orbits:
        G, _, U = floats.levels(k)
        c = np.zeros((32,) * 3)
        c[tuple(G.T)] = U[:, 0]
        rho = 2 * 32**3 * np.fft.fftn(abs(np.fft.ifftn(c))**2).real
        far += size / M**3 * (KAPPA * (rho**2 / np.maximum(n2, 1))[n2 > G2].sum())**0.5
    assert x["beyond the cutoff"] == pytest.approx(far, rel=0.02)

    # (7)', (8)', (9)', with the sums over R as far as |R| = 40 a/2
    n = np.stack(np.meshgrid(*[np.arange(-40, 41)] * 3, indexing="ij")).reshape(3, -1)
    R = A / 2 * np.sqrt((n**2).sum(0)[(n.sum(0) % 2 == 0) & n.any(0)])
    mu, g, h2 = float(p.nu + p.U) / 2, float(p.nu - p.U) / 2, 1.25 * UNIT / M**2

    def strip(a, eta, b, t=0.0, rel=0.0):
        s2, Y, slope = h2 + eta**2, (g + mu + b) / a, a - rel
        assert g - s2 - 2 * (s2 * Y)**0.5 - rel * (Y + t) > 0
        root = (h2**0.5 + (h2 + slope * (mu + b + eta**2 + rel * t))**0.5) / slope
        real, imaginary = mu + b + eta**2 + rel * t + h2 / slope, 2 * eta * root + 2 * h2**0.5 * eta + rel * (root**2 + t)
        return np.hypot(real / 2, imaginary) * np.exp(-eta * M * R).sum()

    energy, density, vectors = ({name: float(y) for name, y in d.items()} for d in (p.energy, p.density, p.vectors))
    c_density, c_vectors = (max(float(Fr(r["c_w^2"][i])) for r in results)**0.5 for i in (0, 1))
    assert terms["4A_f"] == pytest.approx(4 * strip(**energy), rel=1e-3)
    assert x["2B"] == pytest.approx(2 * c_density / density["rel"] * strip(**density), rel=1e-3)
    beta = ((g + mu + vectors["b"]) / vectors["a"] + vectors["t"]) / g
    tau = (mu + vectors["b"] - g) / vectors["a"] + vectors["t"]
    e = np.array([float(Fr(r["u"]) - Fr(r["l"])) for r in results])
    w = np.array([size for _, size in listed]) / M**3
    assert x["alpha"] == pytest.approx(2 * c_vectors * (w * (beta * e + 2 * (beta * tau * e)**0.5)).sum(), rel=1e-6)
    assert float(up - low) == pytest.approx(sum(terms.values()), rel=1e-6)
    assert float(low) == pytest.approx(x["2<l>"] - terms["4A_f"] / 2 - x["D(rho,rho)/2"] - terms["4 tau"] / 2, abs=1e-6)

    # what A_f and 2 B are bounds for: the errors of the grid, here against a finer one with the same H
    fine = Floats(10)
    fine.rho = floats.rho
    other, _, _, fine_band = fine.step()
    assert abs(band - fine_band) < terms["4A_f"] / 2 and (2 * floats.hartree(new - other))**0.5 < x["2B"]


def test_mismatch_of_the_density(floats, parts):
    """rho is self-consistent up to what the trial states miss; a tenth more of it changes the norm by a tenth of its own."""
    p, pot, listed, results = parts
    x = q.enclosure(p, pot, listed, results)[3]
    near = float(x["|rho~-rho|"] - x["beyond the cutoff"])
    assert 0 < near < 0.01
    p = copy.copy(p)
    p.rho = {G: y * Fr(11, 10) for G, y in p.rho.items()}
    after = float(q.enclosure(p, pot, listed, results)[3]["|rho~-rho|"] - x["beyond the cutoff"])
    assert abs(after - 0.1 * (2 * floats.hartree(floats.rho))**0.5) <= near + 1e-9


def test_c_w_against_long_sums(parts, monkeypatch):
    """c_w^2 >= kappa L_k(G)/|G|^2, with L summed in floats over |K| <= 40; and equal at the images of k."""
    monkeypatch.setattr(q.rhf3k, "RADIUS", 20)                             # as in check.py
    pot, x = parts[1], np.arange(-41, 42)
    K = np.concatenate([np.stack(np.meshgrid(*[x[x % 2 == i]] * 3, indexing="ij")).reshape(3, -1).T for i in (0, 1)])
    K = K[(K**2).sum(1) <= 1600]
    k, ts = (Fr(1, 4), Fr(1, 2), Fr(-1, 8)), [Fr(1, 2), Fr(3, 2)]
    got = [float(c) for c in q.rhf3k.c_w_squared(pot, k, ts)]
    k0 = np.array(k, float)
    for t, c2 in zip(ts, got):
        inverse = 1 / (UNIT * ((K + k0)**2).sum(1) + float(t))
        best = max(KAPPA * (inverse / (UNIT * ((K + k0 + G)**2).sum(1) + float(t))).sum() / np.dot(G, G) for G in lattice(12) if any(G))
        assert best < c2 < 1.3 * best
    image = [float(c) for c in q.rhf3k.c_w_squared(pot, (-k[2], k[0], -k[1]), ts)]
    assert image == pytest.approx(got, rel=1e-12)


def test_conditions_of_the_proof_are_not_asserts(draft, monkeypatch):
    """python -O drops asserts. (12) needs r > 2c + |G|, which r = 4 violates for |G| = 2."""
    q.setup(draft)
    monkeypatch.setattr(q.rhf3k, "RADIUS", 4)
    with pytest.raises(q.Undecided, match="RADIUS"):
        q.rhf3k.c_w_squared(q.STATE["pot"], (Fr(0),) * 3, [Fr(1)])
    task, why, out, *_ = q.job(("k", [0, 0, 0]))
    assert "RADIUS" in why and out is None
    found = [(path.parent.name, f.name) for path in q.SOURCES for f in ast.walk(ast.parse(path.read_text())) if isinstance(f, ast.FunctionDef)
             for x in ast.walk(f) if isinstance(x, ast.Assert)]
    assert found == []


def printed(text):
    """The numbers of `describe`: the width, the others by name, and the interval for D(rho, rho)/2."""
    first, second = text.splitlines()[:2]
    width, terms = first.removeprefix("width ").split(" = ")
    rest, interval = second.removeprefix("with ").rsplit("; D(rho,rho)/2 ", 1)
    x = {name: Fr(value) for name, value in (part.rsplit(" ", 1) for part in f"{terms}; {rest}".split("; "))}
    return Fr(width), x, [Fr(value) for value in interval.split(" to ")]


def test_printed_bounds_are_rounded_outward(full, parts):
    """Made-up numbers that rounding to nearest gets wrong, then every number that the run printed, read back and compared."""
    ball = q.ball
    width, x, hartree = printed(q.describe(Fr(-1), Fr("-0.99942991"), {"4A_f": ball("1.00001e-6"), "4 tau": ball("4.40012e-5")},
                                           {"2<l>": ball("-0.358211"), "2<u>": ball("-0.358209"), "alpha": ball("1.00001e-3"),
                                            "D(rho,rho)/2": ball("1/3")}))
    assert width == Fr("5.701e-4") and hartree == [Fr("0.33333333"), Fr("0.33333334")]
    assert x == {"4A_f": Fr("1.0001e-6"), "4 tau": Fr("4.4002e-5"), "2<l>": Fr("-0.35822"), "2<u>": Fr("-0.3582"), "alpha": Fr("1.0001e-3")}
    assert q.point({"l": "-0.1234567891", "u": "-0.1234567889", "margin": "0.03269", "c_w^2": ["2", "4"]}) == (
        "lambda_1 in [-0.123456790, -0.123456788], u - l 2e-10, margin 0.0326 u, c_w 1.415, 2")

    (low, up), out = full[2], "\n".join(full[3])
    _, _, terms, detail = q.enclosure(*parts)
    width, x, hartree = printed(out[out.index("width "):])
    assert up - low <= width <= (up - low) * Fr(1001, 1000)
    ends = {name: (q.kpoint.fraction(y.lower()), q.kpoint.fraction(y.upper())) for name, y in {**terms, **detail}.items()}
    lower, upper = ends.pop("D(rho,rho)/2")
    assert hartree[0] <= lower and upper <= hartree[1] and set(x) == set(ends)
    for name, (lower, upper) in ends.items():
        assert x[name] <= lower if name == "2<l>" else x[name] >= upper, name
    margin = out[out.index("\nk: "):].split("smallest margin ")[1].split(" u")[0]
    assert Fr(margin) <= min(Fr(r["margin"]) for r in parts[3])


# --- what must be rejected --------------------------------------------------------------------------------------------------------

def test_orbits_must_be_complete(parts):
    p, pot, listed, results = parts
    q.complete(listed, M)
    i = next(i for i, (j, _) in enumerate(listed) if len({abs(x) for x in j}) == 3)
    (j, size), rest = listed[i], listed[:i] + listed[i + 1:]
    image = (-j[2], j[0], j[1])
    for bad, why in ((rest, "missing"), (listed + [(j, size)], "twice"), (rest + [(image, size), (j, size)], "twice"),
                     (rest + [(j, size + 1)], "points, not"), (rest + [((1, 0, 0), size)], "not a point")):
        with pytest.raises(q.NotProven, match=why):
            q.enclosure(p, pot, bad, results)
    with pytest.raises(q.NotProven, match="every orbit"):
        q.enclosure(p, pot, listed, results[:-1])


def test_orbits_far_out_do_not_wrap():
    """In int64 the sums of two coordinates near 2^62 wrap; a float j is not a point at all."""
    assert q.complete([((0, 0, 0), 1)], 1) is None and q.complete([((2**40, 0, 0), 1)], 1) is None
    for j, why in (((2**62, 2**62, 0), "too large"), ((2**70, 0, 0), "too large"), ((0.0, 0.0, 0.0), "Python integers")):
        with pytest.raises(q.NotProven, match=why):
            q.complete([(j, 1)], 1)


def test_results_of_another_certificate_are_not_used(draft, log, monkeypatch, tmp_path):
    def used(cert):
        x = q.Log(log, q.key(cert))
        x.file.close()
        return len(x.done), x.unused
    n = len(q.orbits(M)) + 1
    assert used(draft) == (n, 0)
    proof = draft["proof"]
    G, x = next(iter(proof["rho"]["coefficients"].items()))
    for value, *path in ((x + 1, "rho", "coefficients", G), (M + 1, "grid"), (str(Fr(proof["nu"]) + Fr(1, 1000)), "nu"),
                         (str(Fr(proof["U"]) - Fr(1, 1000)), "U"), (proof["far"] + 1, "far"), ("0.9", "vectors", "t"),
                         ("9", "kinetic", 0, "b"), (31, "count", "E")):
        assert used(changed(draft, value, "proof", *path)) == (0, n), path
    assert used(changed(draft, "7.5", "model", "a_bohr")) == (0, n)
    source = tmp_path / "kpoint.py"
    source.write_text((HERE / "kpoint.py").read_text() + "\n")
    monkeypatch.setattr(q, "SOURCES", [source if path.name == "kpoint.py" else path for path in q.SOURCES])
    assert used(draft) == (0, n)


def test_the_sum_checks_U_again(parts):
    p, pot, listed, results = parts
    p = copy.copy(p)
    p.U = max(Fr(r["u"]) for r in results) - Fr(1, 10**9)
    with pytest.raises(q.NotProven, match="gap"):
        q.enclosure(p, pot, listed, results)


def test_a_pair_that_is_not_proven(draft, tmp_path):
    b = Fr(draft["proof"]["kinetic"][0]["b"])
    verdicts, bounds, computed = rerun(changed(draft, str(b - Fr(1, 10)), "proof", "kinetic", 0, "b"), tmp_path / "log")
    assert (verdicts, bounds, computed) == (("UNKNOWN", "UNKNOWN"), None, 1)
    for part in ("energy", "density", "vectors"):
        with pytest.raises(ValueError, match="pairs that are proven"):
            q.parse(changed(draft, "0.4", "proof", part, "a"))


def test_wrong_gap_is_not_proven(floats, draft):
    """nu above the second level at some k, or U below the first."""
    first, second = ([floats.levels(k)[1][i] for k, _ in floats.orbits] for i in (0, 1))
    at = lambda i: ("k", [round(x * M) for x in floats.orbits[i][0]])
    q.setup(draft)
    assert q.job(at(np.argmin(second)))[1] is None
    q.setup(changed(draft, f"{min(second) + 0.01:.4f}", "proof", "nu"))
    assert q.job(at(np.argmin(second)))[1]
    q.setup(changed(draft, f"{max(first) - 0.001:.4f}", "proof", "U"))
    assert q.job(at(np.argmax(first)))[1]


def test_results_from_the_log_are_checked(draft, full, parts, log):
    """Lines with a valid seal and a value of the wrong type, sign or length. None may reach the sum."""
    p, pot, listed, results = parts
    r = results[3]
    more = str(Fr(r["u"]) + 1)
    for bad in ({**r, "l": float(Fr(r["l"]))}, {**r, "u": None}, {**r, "far": "-1"}, {**r, "margin": "-1/8"}, {**r, "c_w^2": ["-1", "1"]},
                {**r, "c_w^2": r["c_w^2"][:1]}, {**r, "c_w^2": [0.01, 0.01]}, {**r, "density": r["density"] + [0]},
                {**r, "density": r["density"][:-1]}, {**r, "density": [float(x) for x in r["density"]]},
                {**r, "density": [2**70] + r["density"][1:]}, {**r, "density": [True] + r["density"][1:]}, {**r, "l": more}, {**r, "new": 1},
                {name: x for name, x in r.items() if name != "margin"}, None):
        with pytest.raises(q.NotProven, match="result in the log"):
            q.enclosure(p, pot, listed, results[:3] + [bad] + results[4:])
    lines = log.read_text().splitlines(keepends=True)
    assert json.loads(lines[0])["task"][0] == "kinetic"
    for out in ({"margin": "-1/8"}, {"margin": 0.5}, {}, None):                # (3)' itself, with a seal that fits
        line = {**json.loads(lines[0]), "out": out}
        line.pop("seal")
        log.write_text(json.dumps({**line, "seal": q.seal(line)}) + "\n" + "".join(lines[1:]))
        assert rerun(draft, log) == (("UNKNOWN", "UNKNOWN"), None, 0)


def test_a_failure_of_the_float_solver_costs_one_k(draft, monkeypatch):
    for error in (np.linalg.LinAlgError("no convergence"), RuntimeError("ARPACK")):
        def solver(*args, **options):
            raise error
        q.setup(draft)
        monkeypatch.setitem(q.STATE, "solver", solver)
        assert "eigensolver failed" in q.job(("k", [0, 0, 0]))[1]


def test_sources_changed_during_the_run(draft):
    """The workers load the sources again: what a changed file gives must not go into the log under the old hash."""
    q.setup(draft, q.key(draft))
    assert q.job(("k", [0, 0, 0]))[1] is None
    q.setup(draft, "the hash before the change")
    assert "changed during the run" in q.job(("k", [0, 0, 0]))[1]


def test_command_line_refuses_what_it_would_ignore(monkeypatch, tmp_path):
    for args in (["run", "cert", "log", "0,0,0"], ["trial", "cert", "log", "0,0,0", "--recompute"]):
        monkeypatch.setattr("sys.argv", ["check.py", *(str(tmp_path / x) if x in ("cert", "log") else x for x in args)])
        with pytest.raises(SystemExit) as stop:
            q.main()
        assert stop.value.code == 2


@pytest.mark.parametrize("path", [("E_low",), ("model", "a_bohr"), ("model", "pseudopotential", "C1"), ("proof", "nu"), ("proof", "kinetic", 0, "b"),
                                  ("proof", "energy", "eta")], ids=lambda path: ".".join(map(str, path)))
@pytest.mark.parametrize("text", ["1/0", "1_100", "1\n", " 1", "\u0661", "1e100"])
def test_command_line_calls_a_bad_number_malformed(draft, path, text, monkeypatch, tmp_path, capsys):
    cert = draft if "E_low" in draft else {**draft, "E_low": "-2", "E_high": "0"}
    q.parse(cert)
    (tmp_path / "cert").write_text(json.dumps(changed(cert, text, *path)))
    monkeypatch.setattr("sys.argv", ["check.py", "run", str(tmp_path / "cert"), str(tmp_path / "log")])
    monkeypatch.setattr(q, "enclosure", None)                              # nothing is to be computed
    monkeypatch.setattr(q, "job", None)
    assert q.main() == 1
    assert capsys.readouterr().out.startswith("MALFORMED ValueError: ")
    assert not (tmp_path / "log").exists()


@pytest.mark.parametrize("name", ["1_1 1 1", "+1 1 1", "01 1 1", "1 1 1\n", "\u0661 1 1", "1  1 1"])
def test_names_of_coefficients_are_written_in_one_way(draft, name):
    rho = dict(draft["proof"]["rho"]["coefficients"])
    rho[name] = rho.pop("1 1 1")
    with pytest.raises(ValueError):
        q.parse(changed(draft, rho, "proof", "rho", "coefficients"))


# --- the log ----------------------------------------------------------------------------------------------------------------------

def test_resume_after_a_kill(draft, full, log):
    """Two results missing, a third torn, and a fourth damaged: four are computed again, and the enclosure is the same."""
    lines = log.read_bytes().splitlines(keepends=True)
    line = json.loads(lines[2])
    line["out"]["l"] = line["out"]["u"]                                    # still JSON, still the right key
    lines[2] = json.dumps(line).encode() + b"\n"
    log.write_bytes(b"".join(lines[:-3]) + lines[-3][:200])
    verdicts, bounds, computed = rerun(draft, log)
    assert computed == 4 and bounds == full[2]
    assert rerun(draft, log) == (verdicts, bounds, 0)
    assert all(json.loads(x) for x in log.read_text().splitlines())


def test_one_writer_and_recompute(draft, log):
    first = q.Log(log, q.key(draft))
    with pytest.raises(SystemExit, match="in use"):
        q.Log(log, q.key(draft))
    first.file.close()
    before, backup = log.read_bytes(), log.with_name("log.old")
    backup.write_text("an older backup\n")
    again = q.Log(log, q.key(draft), recompute=True)
    assert not again.done and not again.unused and log.read_bytes() == b"" and backup.read_bytes() == before
    again.add(("k", [0, 0, 0]), {}, 0, 0)
    again.file.close()
    resumed = q.Log(log, q.key(draft))
    assert len(resumed.done) == 1
    resumed.file.close()


@pytest.mark.parametrize("link", [os.link, os.symlink])
def test_recompute_when_the_backup_is_the_log_itself(draft, log, link):
    """rename does nothing if both names are hard links to one file: the old results would be read as new ones."""
    before = log.read_bytes()
    link(log, log.with_name("log.old"))
    with pytest.raises(SystemExit, match="same file"):
        q.Log(log, q.key(draft), recompute=True)
    assert log.read_bytes() == before


def test_recompute_reads_no_log_that_appears_after_the_backup(draft, log, monkeypatch):
    before, replace = log.read_bytes(), os.replace

    def then_someone_writes(source, target):
        replace(source, target)
        Path(source).write_bytes(before)
    monkeypatch.setattr(q.os, "replace", then_someone_writes)
    with pytest.raises(SystemExit, match="exists again"):
        q.Log(log, q.key(draft), recompute=True)
    assert log.read_bytes() == before


def test_recompute_leaves_a_run_in_progress_alone(draft, log):
    before = log.read_bytes()
    running = q.Log(log, q.key(draft))
    with pytest.raises(SystemExit, match="in use"):
        q.Log(log, q.key(draft), recompute=True)
    assert not log.with_name("log.old").exists() and log.read_bytes() == before
    running.add(("k", [0, 0, 0]), {}, 0, 0)
    running.file.close()
    assert log.read_bytes().startswith(before) and len(log.read_bytes()) > len(before)


@pytest.mark.parametrize("recompute", [False, True])
def test_log_moved_away_before_it_is_locked(draft, log, monkeypatch, recompute):
    """Another --recompute between the opening of the file and its lock: the lock would be on LOG.old, or LOG.old be moved again."""
    before, real = log.read_bytes(), q.fcntl.flock

    def moved_first(file, how):
        os.replace(log, log.with_name("log.old"))
        log.write_text("the log of the other run\n")
        real(file, how)
    monkeypatch.setattr(q.fcntl, "flock", moved_first)
    with pytest.raises(SystemExit, match="in use"):
        q.Log(log, q.key(draft), recompute=recompute)
    assert log.read_text() == "the log of the other run\n" and log.with_name("log.old").read_bytes() == before


def test_density_of_the_checker_and_of_the_float_step_agree(draft, full):
    """rho~ of the complete grid from two sides: exact convolutions of the trial vectors in check.py, and the Fourier transforms of
    measure.py, from which rho is made. With psi^2 for |psi|^2 there, the two were 0.2 apart for helium and no test compared them."""
    p, log = q.parse(draft), [json.loads(line) for line in full[0].read_text().splitlines()]
    pot, listed = q.kpoint.Potential(p.rho, p.a, p.psp, p.g2, p.far), q.orbits(M)
    out = {tuple(line["task"][1]): line["out"] for line in log if line["task"][0] == "k"}
    theirs = np.array([[float(x) for x in out[j]["density"]] for j, _ in listed]) / 2.0**60
    theirs = np.array([size for _, size in listed]) @ theirs / M**3
    measure = make.measure
    d, new = measure.step(WAVES * UNIT, M, pot=measure.kpoint.Potential(p.rho, p.a, p.psp, p.g2, None))
    mine = new.ravel()[d.index(np.array(pot.orbits))]
    assert abs(theirs).max() > 0.5
    assert mine == pytest.approx(theirs, abs=1e-5)
    rho = np.array([float(p.rho.get(G, 0)) for G in pot.orbits])
    x = q.enclosure(p, pot, listed, [out[j] for j, _ in listed])[3]
    near, far = float((x["|rho~-rho|"] - x["beyond the cutoff"]).mid()), float(x["beyond the cutoff"].mid())
    assert near < 1e-4 and measure.dual(pot, mine - rho) == pytest.approx(near, abs=1e-5)
    beyond = np.where(d.inside & (d.G2 > p.g2), new, 0)                       # the small model keeps so few G that this part is the larger
    assert d.dual2(beyond)**0.5 == pytest.approx(far, rel=1e-2)
