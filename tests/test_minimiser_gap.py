"""experiments/minimiser_gap: the constants of notes/minimiser-from-interval.md, against other ways to compute them, and its inequalities on
small models in floats."""
import dataclasses
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from plain_imports import PlainImports

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "experiments" / "minimiser_gap"
with PlainImports(FOLDER):
    import evaluate as ev

BY_NAME = {cr.name: cr for cr in ev.CRYSTALS}
NAMES = sorted(BY_NAME)


@pytest.fixture(autouse=True)
def precision():
    ev.ctx.prec = 128


@pytest.fixture(scope="module")
def values():
    ev.ctx.prec = 128
    return {name: ev.evaluate(cr) for name, cr in BY_NAME.items()}


def real_space(cr):
    """Basis of the lattice as rows, and the positions of the atoms, written here a second time."""
    if cr.kind == "fcc":
        a = {"ar": 10.04, "fcc": 7.4}[cr.name]
        return a / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]), np.zeros((1, 3))
    a = 27.38**0.5
    basis = np.array([[a, 0, 0], [-a / 2, a * 3**0.5 / 2, 0], [0, 0, a * (8 / 3)**0.5]])
    return basis, np.array([[1, 2, 0.75], [-1, -2, -0.75]]) / 3 @ basis


def waves(cr, cut):
    """Reciprocal vectors with 0 < |G| <= cut, from the basis in space."""
    basis, _ = real_space(cr)
    m = (np.linalg.norm(basis, axis=1) * cut / (2 * np.pi)).astype(int) + 1
    g = np.stack(np.meshgrid(*[np.arange(-i, i + 1) for i in m], indexing="ij"), -1).reshape(-1, 3)
    G = g @ (2 * np.pi * np.linalg.inv(basis).T)
    size = np.linalg.norm(G, axis=1)
    return G[(size > 1e-9) & (size <= cut)]


def test_record_is_what_the_program_gives(values):
    assert json.loads((FOLDER / "results.json").read_text()) == ev.table(values)


def test_note_quotes_the_record():
    text = (ROOT / "notes" / "minimiser-from-interval.md").read_text().replace("−", "-")
    for name, row in json.loads((FOLDER / "results.json").read_text()).items():
        for key, value in row.items():
            if key not in ("p2", "density_distance", "trial_gap"):
                assert value.replace("E", "e") in text, (name, key)


@pytest.mark.parametrize("name", NAMES)
def test_constants_against_plain_sums(name, values):
    """Lattice, potential and sums again in numpy, from vectors in space. The bounds exceed the sums by what the proved tail gives away
    against the integral over |G| > R, and by nothing else: here this is computed a second time."""
    cr, v = BY_NAME[name], values[name]
    basis, atoms = real_space(cr)
    omega = abs(np.linalg.det(basis))
    assert omega == pytest.approx(float(cr.omega), rel=1e-12)
    cut = 30.0
    G = waves(cr, cut)
    g2 = (G**2).sum(1)
    h = 8 * np.pi / omega / g2
    tail = omega / (2 * np.pi**2) / cut * 8 * np.pi / omega
    unit, sides = {"fcc": (2 * np.pi / float(cr.edge2)**0.5, [3**0.5] * 3),
                   "hcp": (np.pi / (6 * float(cr.edge2))**0.5, [32**0.5, 32**0.5, 3])}[cr.kind]
    R, rho = unit * cr.bound**0.5, unit * sum(sides) / 2
    start = R - 2 * rho
    excess = 4 / np.pi * (1 / start + rho / start**2 + rho**2 / (3 * start**3) - 1 / R)
    sigma4 = (h / g2).sum() + tail
    assert float(v["sigma4"]) == pytest.approx(sigma4 + excess, rel=1e-3)
    assert float(v["sigma4"]) > sigma4
    Z, r, c1, c2 = {"ar": (8, 0.4, -7.1, 0.0)}.get(name, (2, 0.2, -9.11202340, 1.69836797))
    q2 = g2 * r * r
    V = 2 / omega * np.exp(-q2 / 2) * (-4 * np.pi * Z / g2 + (2 * np.pi)**1.5 * r**3 * (c1 + c2 * (3 - q2)))
    total = (abs(V) * abs(np.exp(1j * G @ atoms.T).sum(1))).sum()
    assert float(v["sum_V"]) == pytest.approx(total, rel=1e-4)
    p2 = float(v["p2"])
    S = (h * np.minimum(1, 4 * p2 / g2)).sum() + 4 * p2 * tail
    assert float(v["form_coulomb_min"])**2 / (2 * float(v["w"])) == pytest.approx(S + 4 * p2 * excess, rel=2e-3)
    assert float(v["K"]) == pytest.approx(total + 2 * cr.n * float(v["depth"]), rel=1e-4)


@pytest.mark.parametrize("name", NAMES)
def test_depth_of_the_coulomb_kernel(name, values):
    """-g at many points, smoothed a little, stays below g_-; and g_- is the sum of Lemma 3, computed again."""
    cr = BY_NAME[name]
    G = waves(cr, 12.0)
    g2 = (G**2).sum(1)
    h = 8 * np.pi / float(cr.omega) / g2 * np.exp(-0.05 * g2)
    points = np.stack(np.meshgrid(*[np.arange(8) / 8] * 3, indexing="ij"), -1).reshape(-1, 3) @ real_space(cr)[0]
    deepest = -(np.cos(points @ G.T) @ h).min()
    assert 0 < deepest < float(values[name]["depth"])
    t = {"ar": 1.0}.get(name, 0.5)
    again = 8 * np.pi / float(cr.omega) * (t + (np.exp(-t * g2) / g2).sum())
    assert float(values[name]["depth"]) == pytest.approx(again, rel=1e-6)


@pytest.mark.parametrize("name", NAMES)
def test_form_bound_on_bloch_functions(name):
    """D(|u|^2, |u|^2) <= S(p^2), for smooth and rough u and several k."""
    cr = BY_NAME[name]
    sums = ev.Sums(cr, 2000)
    rng = np.random.default_rng(3)
    size, half = 20, 4
    dual = 2 * np.pi * np.linalg.inv(real_space(cr)[0]).T
    g = np.stack(np.meshgrid(*[np.fft.fftfreq(size, 1 / size)] * 3, indexing="ij"), -1)
    g2 = ((g @ dual)**2).sum(-1)
    inside = (abs(g) <= half).all(-1)
    h = np.divide(8 * np.pi / float(cr.omega), g2, out=np.zeros_like(g2), where=g2 > 0)
    for width in (0.1, 0.5, 2.0, 50.0):
        for rough in (0, 1):
            k = rng.uniform(-0.5, 0.5, 3)
            t = (((g + k) @ dual)**2).sum(-1)
            u = np.exp(-t / width) * inside * (1 + rough * (rng.normal(size=t.shape) + 1j * rng.normal(size=t.shape)))
            u = u / np.linalg.norm(u)
            n = np.fft.fftn(abs(np.fft.ifftn(u) * size**3)**2) / size**3     # no aliasing: differences stay within 8 < 10
            assert abs(n[0, 0, 0] - 1) < 1e-12
            p2 = float((t * abs(u)**2).sum())
            assert (h * abs(n)**2).sum() <= float(sums.S(ev.arb(p2)))


def test_bounds_follow_from_their_formulas(values):
    for name, v in values.items():
        x = {key: float(value) for key, value in v.items()}
        n = BY_NAME[name].n
        assert x["density_distance"] == pytest.approx((2 * x["w"])**0.5)
        assert x["b"] == pytest.approx(x["a"] * x["sigma4"])
        assert x["trial_top"] < x["top"] < x["bottom"] < x["trial_bottom"]
        assert x["bottom"] == pytest.approx(x["trial_bottom"] - x["form_coulomb_min"])
        assert x["states_HS2"] == pytest.approx(x["w"] / x["gap"])
        assert x["bounded_A"] == pytest.approx(2 * (2 * n * x["w"] / x["gap"])**0.5 + 2 * x["w"] / x["gap"])
        c = 2 * (x["bottom"] + x["K"] + 1) / x["gap"]
        assert x["kinetic_A"] == pytest.approx(4 * (n * (x["top"] + x["K"] + 1) * c * x["w"] / 2)**0.5 + c * x["w"])


def test_refusals():
    cr = BY_NAME["fcc"]
    lower, upper, top, bottom, tau = ev.records(cr)
    with pytest.raises(ValueError, match="empty"):
        ev.evaluate(cr, (upper, lower, top, bottom, tau), 1000)
    with pytest.raises(ValueError, match="gap"):
        ev.evaluate(cr, (lower, lower + Fraction(1, 1000), top, bottom, tau), 1000)
    with pytest.raises(ValueError, match="V_nl"):
        ev.evaluate(dataclasses.replace(cr, nonlocal_blocks=(((Fraction(-1),),),)))


# The inequalities on a small convex model: K points of equal weight, matrices of size N, densities 2 mean Tr(B_j gamma_k).

class Model:
    def __init__(self, seed, offsets, n=2, N=6, terms=4, strength=0.3):
        rng = np.random.default_rng(seed)

        def hermitian(scale):
            x = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
            return scale * (x + x.conj().T) / 2
        self.n, self.N = n, N
        self.h0 = np.array([np.diag(np.arange(N) * 1.0 + 2.0 * (np.arange(N) >= n)) + hermitian(0.1) + c * np.eye(N) for c in offsets])
        self.B = np.array([hermitian(0.4) for _ in range(terms)])
        self.c = strength * rng.uniform(0.5, 1, terms)

    def density(self, g):
        return 2 * np.einsum("jab,kba->j", self.B, g).real / len(g)

    def H(self, rho):
        return self.h0 + np.einsum("j,jab->ab", self.c * rho, self.B)

    def D(self, rho):
        return float((self.c * rho**2).sum())

    def energy(self, g):
        return 2 * np.einsum("kab,kba->", self.h0, g).real / len(g) + self.D(self.density(g)) / 2

    def sea(self, H, fixed):
        """The state that minimises the linear energy: n levels at each k, or the lowest n K levels of all."""
        e, u = np.linalg.eigh(H)
        if fixed:
            f = np.tile(np.arange(self.N) < self.n, (len(H), 1))
        else:
            f = e <= np.sort(e.ravel())[self.n * len(H) - 1]
        return np.einsum("kai,ki,kbi->kab", u, f, u.conj())

    def minimise(self, fixed, steps=400):
        """Steps towards the sea with the best length. The linear term is a proved bound of what is left."""
        g = self.sea(self.h0, fixed)
        for _ in range(steps):
            H = self.H(self.density(g))
            d = self.sea(H, fixed) - g
            slope = 2 * np.einsum("kab,kba->", H, d).real / len(g)
            if slope > -1e-13:
                break
            curve = self.D(self.density(d))
            g = g + d * (min(1, -slope / curve) if curve > 0 else 1)
        return g, -slope


def test_distances_on_a_model():
    rng = np.random.default_rng(8)
    for seed in range(5):
        m = Model(seed, (0.0, 0.2, 0.5))
        best, left = m.minimise(False)
        assert left < 1e-10
        H = m.H(m.density(best))
        e = np.linalg.eigvalsh(H)
        g = e[:, m.n].min() - e[:, m.n - 1].max()
        assert g > 0.5
        for size in (0.01, 0.1, 1.0):
            x = rng.normal(size=H.shape) + 1j * rng.normal(size=H.shape)
            trial = m.sea(H + size * (x + x.conj().transpose(0, 2, 1)), False)
            trial = (1 - size / 5) * trial + size / 5 * m.n / m.N * np.eye(m.N)          # not a projector either
            w = m.energy(trial) - m.energy(best) + 1e-9
            assert m.D(m.density(trial - best)) <= 2 * w
            assert (abs(trial - best)**2).sum() / len(H) <= w / g
            A = x + x.conj().transpose(0, 2, 1)
            A = A / np.linalg.norm(A, 2, axis=(1, 2))[:, None, None]
            change = abs(2 * np.einsum("kab,kba->", A, trial - best).real / len(H))
            assert change <= 2 * ((2 * m.n * w / g)**0.5 + w / g)


def test_fixing_the_number_at_each_k_costs_energy_exactly_when_bands_overlap():
    seen = set()
    for seed in range(3):
        for shift in (0.0, 1.0, 5.0, 8.0):
            m = Model(seed, (0.0, shift))
            fixed, left = m.minimise(True)
            assert left < 1e-7
            e = np.linalg.eigvalsh(m.H(m.density(fixed)))
            overlap = e[:, m.n - 1].max() - e[:, m.n].min()
            free, _ = m.minimise(False)
            difference = m.energy(fixed) - m.energy(free)
            assert difference > 1e-3 if overlap > 0.05 else abs(difference) < 1e-6
            seen.add(overlap > 0.05)
    assert seen == {True, False}


def line_integral(level, low, high):
    """Of level + x over low < x < high."""
    return level * (high - low) + (high**2 - low**2) / 2


def test_the_overlapping_model_of_proposition_7():
    """In exact fractions; x = k_1 is uniform on [-1/2, 1/2], so means over the zone are integrals over x."""
    half, mu = Fraction(1, 2), Fraction(-7, 4)
    levels = Fraction(-2), Fraction(-3, 2)
    filled = [mu - level for level in levels]                                            # wave j is filled for x below this
    assert filled == [Fraction(1, 4), Fraction(-1, 4)] and sum(x + half for x in filled) == 1
    fixed = 2 * line_integral(levels[0], -half, half)
    energy = 2 * sum(line_integral(level, -half, x) for level, x in zip(levels, filled, strict=True))
    below = sum(mu * (x + half) - line_integral(level, -half, x) for level, x in zip(levels, filled, strict=True))       # mean of Tr(H-mu)_-
    assert (fixed, energy, below, 2 * mu - 2 * below) == (-4, Fraction(-33, 8), Fraction(5, 16), Fraction(-33, 8))
    top, bottom = levels[0] + half, levels[1] - half                                     # M and m
    assert (top, bottom) == (Fraction(-3, 2), -2) and bottom < mu < top
    assert levels[1] + half == -1 < 0                                                    # the other levels are kinetic energies, >= 0
    note = (ROOT / "notes/minimiser-from-interval.md").read_text()
    for said in ("I_n = −4,     I = −33/8 = L(s,μ)", "μ = −7/4", "M = −3/2 > m = −2", "2(−51/32 − 15/32) = −33/8", "= 5/16", "I_n − I = 1/8 Ry"):
        assert said in note
    # Polynomial occupations p(x) and 1 - p(-x): mean trace 1, energy falling towards I from above.
    def mean_x(degree):
        """Means of p and of x p(x) for the Bernstein polynomial of the step 1(x < 1/4); of beta densities on [0,1]."""
        js = [j for j in range(degree + 1) if Fraction(j, degree) < Fraction(3, 4)]
        mean = Fraction(len(js), degree + 1)
        return mean, sum(Fraction(j + 1, (degree + 1) * (degree + 2)) for j in js) - mean / 2
    previous = Fraction(-4)
    for degree in (6, 10, 50, 250, 1250):
        p0, p1 = mean_x(degree)
        now = 2 * (levels[0] * p0 + p1 + levels[1] * (1 - p0) + p1)                      # the mean of x (1 - p(-x)) is that of x p(x)
        assert energy < now < previous
        previous = now
    assert previous - energy < Fraction(1, 500)


def test_the_touching_model():
    """Levels -1 + min(x,0) and -1 + max(x,0), both filled for x < 0, at the level mu = -1."""
    half = Fraction(1, 2)
    energy = 2 * (line_integral(Fraction(-1), -half, 0) - half)                          # the second level is -1 on x < 0
    below = -line_integral(Fraction(0), -half, 0)
    assert energy == -2 - 2 * below == Fraction(-9, 4)
    waves = np.array([1, 1]) / 2**0.5
    assert abs(waves[0] * waves[1]) > 0.49                                               # |(e1+e2)/sqrt 2|^2 has a Fourier coefficient 1/2: not constant


def test_the_review_is_the_file_the_note_names():
    found = hashlib.sha256((FOLDER / "reading.md").read_bytes()).hexdigest()
    assert found == json.loads((FOLDER / "reading.md.clean.json").read_text())["output_sha256"]
    for name in ("notes/minimiser-from-interval.md", "experiments/minimiser_gap/README.md"):
        assert found in (ROOT / name).read_text()
