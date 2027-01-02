"""residual_bound.py on a coarse frame that is made here: its numbers against floats from other code, against the checker without exchange, and
with faults planted in the run or in the data."""
import copy
import json
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest
from flint import arb, ctx
from plain_imports import PlainImports

HERE = Path(__file__).resolve().parents[1] / "experiments"
PROGRAMS = PlainImports(*[HERE / x for x in ("lda_certificate", "gaproute", "gaproute_bands")])
with PROGRAMS:
    import check
    import core
    import cuberoot
    import energy
    import frame_make as fm
    import residual_bound as rb

RADIUS, REACH, BOX, COLUMNS, DEGREES, Q = 5.0, 22.0, 54, 6, (3, 3, 2), Fr(14)
ORDERS = (8, 8, 7)                                                           # more Gauss points than the program takes
LOOSE = Fr(1, 100)                                                           # Ry^2: p is not good at such a small q
KAPPA_HA, BETA_HA = Fr(1, 10), Fr(7, 10)                                     # plausible, not proved
pytestmark = pytest.mark.xdist_group("lda_residual")


@pytest.fixture(scope="module", autouse=True)
def programs():
    with PROGRAMS, ctx.workprec(energy.PREC):
        yield


def make(path, exchange):
    """A frame on its own density. That density comes from k = 0 alone, so the Hartree remainder is large enough to be seen."""
    box, g = fm.Box(REACH**2, BOX), fm.sphere(RADIUS)
    if not exchange:
        box.root = lambda rho, *_: 0 * rho
    x = fm.scf(box, g, *fm.irreducible(1), tol=1e-9)
    space = fm.Space(box, g, box.potential(x["rho"], box.root(x["rho"])), x["vectors"])
    c = fm.snapshots(space, (3, 3, 2))
    u = fm.columns(space, c, COLUMNS)
    fm.build(path, box, g, u, x["rho"], DEGREES, ((u @ space.q.T @ c.T)**2).mean(1), exchange)
    return check.load(path)[0]


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    return make(tmp_path_factory.mktemp("residual") / "x.xz", True)


@pytest.fixture(scope="module")
def hint(data):
    return rb.propose(data, Q)


@pytest.fixture(scope="module")
def run(data, hint):
    return rb.enclose(data, hint, limit=LOOSE, grid=64)


@pytest.fixture
def same_p(run, monkeypatch):
    """For faults that change neither the density nor p: the bounds of cuberoot.py are those of the right run and are not computed again."""
    monkeypatch.setattr(cuberoot, "prove", lambda *_, **__: run["bounds"])


class Floats:
    """The same quantities from FFTs and Gauss sums in binary64, without core.grams, polynomials in k, or the bins."""

    def __init__(self, data, hint, factor=1.0):
        trial = energy.read(data)
        g, self.u = trial.g, np.ldexp(trial.u.astype(float), -core.U_BITS)
        bound = (RADIUS + REACH + 0.5)**2
        box = self.box = fm.Box(bound, 2 * int(np.abs(core.lattice(fm.CR, int(bound / fm.KAPPA))[0]).max()) + 2)
        known = box.N <= trial.nq
        sigma = np.zeros(len(box.g))
        sigma[1:known.sum()] = (np.ldexp(energy.potential(fm.CR, trial.system.ion, trial.nq, trial.stars).s.astype(float), -core.V_BITS))
        pg, _, a = rb.polynomial(fm.CR, hint, trial.nq)
        self.p = np.zeros(len(box.g))
        self.p[:len(pg)] = np.ldexp(a.astype(float), -cuberoot.P_BITS)
        self.sigma, self.ion = sigma, np.where(known, box.v, 0)
        self.v = self.ion + box.h * sigma - 4 / 3 * fm.CX * factor * self.p
        state = fm.State(box, g, self.u, ORDERS)
        self.k, self.weights = state.points, state.weights
        self.c = np.concatenate([fm.values(f.astype(float), state.t) for f in trial.frames])
        self.inside, self.waves = state.inside, state
        self.trial = trial
        self.hu = np.array([box.back(box.wave(state.at, x) * box.real(self.v), box.at) for x in self.u])
        self.kin = fm.square(box.g)

    def rows(self, c, k, hu=None):
        """(R = H U - U <U,HU>/<U,U>, |G+k|^2, |U|^2) at one k."""
        psi, t = c @ self.u, fm.square(self.box.g + k)
        r = c @ (self.hu if hu is None else hu)
        r[self.inside] += t[self.inside] * psi
        level = r[self.inside] @ psi / (psi @ psi)
        r[self.inside] -= level * psi
        return r, t, psi @ psi

    def squares(self, kappa, beta, s):
        """Means of |R|^2 and of kappa |R|^2/D, the latter with |G+k|^2 itself in D and with its minimum over the zone."""
        total, weighted, lowest = 0.0, 0.0, 0.0
        low = fm.nearest(self.box.g)
        for c, k, w in zip(self.c, self.k, self.weights, strict=True):
            r, t, norm = self.rows(c, k)
            total += w * (r @ r)
            weighted += w * kappa * np.sum(r**2 / ((1 - s) * kappa + s * (t - beta))) / norm
            lowest += w * kappa * np.sum(r**2 / ((1 - s) * kappa + s * (low - beta))) / norm
        return total, weighted, lowest

    def energy(self):
        """(E(P), half |rho - s|_h^2) for the normalised orbitals."""
        norms = np.einsum("pi,ij,pj->p", self.c, self.u @ self.u.T, self.c)
        rho = self.waves.density(self.c, 1 / norms)                             # two electrons
        one = 0.0
        ion = np.array([self.box.back(self.box.wave(self.waves.at, x) * self.box.real(self.ion), self.waves.at) for x in self.u])
        for c, k, w, norm in zip(self.c, self.k, self.weights, norms, strict=True):
            psi = c @ self.u
            one += 2 * w * (fm.square(self.waves.g + k) @ psi**2 + (c @ ion) @ psi) / norm
        m = 64
        grid = cuberoot.on_grid(self.box.g, rho / fm.OMEGA, m)
        exchange = fm.CX * fm.OMEGA * np.mean(np.abs(grid)**(4 / 3))
        return one + (self.box.h @ rho**2) / 2 - exchange, self.box.h @ (rho - self.sigma)**2 / 2


@pytest.fixture(scope="module")
def floats(data, hint):
    return Floats(data, hint)


def number(x):
    return float(x.mid())


def test_residual_and_omega(run, floats):
    part = rb.needs(run)
    omega, terms, s = rb.omega_bound(part, KAPPA_HA, BETA_HA)
    total, weighted, lowest = floats.squares(2 * float(KAPPA_HA), 2 * float(BETA_HA), float(s))
    assert run["squares"].overlaps(run["R2"])
    assert abs(number(run["R2"]) / total - 1) < 2e-4                         # the two L differ
    assert total <= float(sum(x for _, x, _ in run["bins"])) * (1 + 2e-4)
    assert weighted < lowest <= float(terms["first term"])**2 * (1 + 2e-4)
    assert float(terms["first term"])**2 / lowest < 1.1                      # a minimum per bin instead of per wave, and 1/(1-eps)
    assert omega >= terms["first term"] + terms["second term"]
    # one s that is allowed, one that is not, and a margin that is not positive
    other, _, _ = rb.omega_bound(part, KAPPA_HA, BETA_HA, Fr(0))
    assert other >= omega
    for bad in ((KAPPA_HA, BETA_HA, KAPPA_HA / (KAPPA_HA + BETA_HA)), (KAPPA_HA, BETA_HA, Fr(-1, 10)), (Fr(0), BETA_HA, None), (0.1, BETA_HA, None)):
        with pytest.raises(core.Bad):
            rb.omega_bound(part, *bad)
    # s = 0 leaves |R|^2/(1-eps), whatever kappa is
    again, more, _ = rb.omega_bound(part, 7 * KAPPA_HA, BETA_HA, Fr(0))
    assert abs(float(more["first term"])**2 / (total / (1 - float(run["eps"]))) - 1) < 1e-3 and abs(float(again - other)) < 1e-12


def test_second_term(run, floats):
    """The Hartree potential of rho~ - s and p against rho, on a grid."""
    grid = cuberoot.on_grid
    norms = np.einsum("pi,ij,pj->p", floats.c, floats.u @ floats.u.T, floats.c)
    rho = floats.waves.density(floats.c, 1 / norms)
    dense = grid(floats.box.g, rho / fm.OMEGA, 64)
    field = grid(floats.box.g, floats.box.h * (rho - floats.sigma), 64)
    want = np.sqrt(fm.OMEGA * np.mean(dense * field**2) / 2)
    got, most = (float(x) for x in rb.hartree_of_difference(run))
    assert want <= got < 30 * want and np.abs(field).max() <= most
    p = grid(floats.box.g, floats.p, 64)
    x = 2 * 4 / 3 * 0.75 * (3 / np.pi)**(1 / 3) * (p - np.cbrt(dense))       # Ry
    want = np.sqrt(fm.OMEGA * np.mean(dense * x**2) / 2)
    assert want <= float(rb.ry(run["bounds"].lists(Fr(0))["residual"][1])) < 10 * want       # without the eps^2 part, which is larger here
    assert run["lists"]["residual"][1] > run["bounds"].lists(Fr(0))["residual"][1]
    want = np.abs(x).max()
    assert want <= float(rb.ry(run["lists"]["operator"][1]))                 # crude: max |d| / min p^2, 1000 times as large here


def test_energy(run, floats):
    lo, hi, b, _ = rb.energy_interval(run)
    want, hartree = floats.energy()
    assert lo < want < hi
    assert abs(number(b) + hartree - want) < 2e-5                            # B and the Hartree remainder; the others are far smaller here


def test_sup(run, floats):
    bound, terms = rb.sup_bound(run)
    t = np.stack(np.meshgrid(*[np.linspace(-1, 1, 5)] * 3, indexing="ij"), -1).reshape(-1, 3)
    most = 0.0
    for i, f in enumerate(floats.trial.frames):
        for c, x in zip(fm.values(f.astype(float), t), t, strict=True):
            r, _, norm = floats.rows(c, fm.place(i, x))
            most = max(most, np.sqrt(r @ r / norm))
    assert most <= float(terms["R"]) < 1.5 * most
    assert terms["R"] < bound


def test_record(run, tmp_path):
    hashes = {"frame_sha256": "0", "p_sha256": "1"}
    record = rb.record(run, hashes, Fr(0))
    said = json.dumps(record)
    assert json.loads(said)["for_omega"] == record["for_omega"]
    assert not record["energy"]["conditional"] and not record["sup_QHP"]["conditional"]
    assert Fr(record["energy"]["lower_Ry"]) <= Fr(record["energy"]["lower_exact"]) < Fr(record["energy"]["upper_exact"]) <= Fr(record["energy"]["upper_Ry"])
    omega = rb.omega_record(record["for_omega"], KAPPA_HA, BETA_HA)
    assert "conditional on condition (1)" in omega["condition"] and "1/10 Ha" in omega["condition"]
    assert Fr(omega["omega_Ry_at_most"]) >= Fr(omega["omega_exact"])
    assert Fr(omega["omega2_Ry2_at_most"]) >= Fr(omega["omega_exact"])**2
    assert "certified" not in said + json.dumps(omega)
    with pytest.raises(core.Bad):
        rb.record(run | {"test_only": True}, hashes, Fr(0))


def test_without_exchange(tmp_path):
    """p = 0: the numbers of the checker without exchange, which is run on the same frame."""
    data = make(tmp_path / "bare.xz", False)
    mine = rb.enclose(data, None)
    old = energy.check(data, wrong=("no gap",))["exact"]
    for name, x in (("B0", mine["B0"]), ("R", mine["squares"]), ("q", mine["q"])):
        lo, hi = (Fr(y) for y in old[name])
        a, b = check.ends(x)
        assert max(lo, a) <= min(hi, b), name
    for name, x in (("a", mine["a"]), ("mbar", mine["mbar"]), ("tau", mine["pot"].tau)):
        assert abs(float(Fr(old[name][1])) - number(x)) <= 1e-12 * number(x), name


@pytest.mark.parametrize("fault, text", [("one Gauss point fewer", "the Gauss rule is not exact"), ("row dropped", "a row is missing")])
def test_faults_that_are_refused(data, hint, same_p, fault, text):
    with pytest.raises(core.Bad, match=text):
        rb.enclose(data, hint, limit=LOOSE, grid=64, wrong=(fault,))


def test_gauss_rule(monkeypatch):
    """On a frame with random coefficients of every degree: two points more change nothing, one point less does."""
    rng, shape = np.random.default_rng(1), (3, 3, 2)
    frame = core.Frame(rng.integers(-2**30, 2**30, (*shape, 1, 2)))
    x = {(0, 0): list(rng.normal(size=int(np.prod(energy.x_sizes(frame.shape)))))}
    cr, real = core.CRYSTALS["fcc"], rb.rule
    y = {}
    for fewer in (0, -2, 1):
        def rule(cr, shape, kept, _, fewer=fewer):
            degree, orders = real(cr, shape, kept)
            return degree, [k - fewer for k in orders]
        monkeypatch.setattr(rb, "rule", rule)
        y[fewer] = rb.moments(cr, cr.wedges[0], frame, x, arb(0), "random")[0]
    assert y[0].overlaps(y[-2]) and not y[0].overlaps(y[1])
    assert all(e.rad() <= abs(e.mid()) * arb("1e-20") + arb("1e-10") for e in y[0].entries())


def test_faults_that_move_the_energy(data, hint, run, same_p, floats):
    want, _ = floats.energy()
    lo, hi, *_ = rb.energy_interval(run, wrong=("exchange from p in E",))
    assert not lo < want < hi
    x = rb.enclose(data, hint, limit=LOOSE, grid=64, wrong=("constant dropped",))
    lo, hi, *_ = rb.energy_interval(x)
    assert x["test_only"] and not lo < want < hi
    assert abs(number(x["B0"] - run["B0"] + 2 * run["x0"])) < 1e-3           # the constant is missing for two electrons


def test_wrong_exchange_factor(data, hint, run, same_p, floats):
    x = rb.enclose(data, hint, limit=LOOSE, grid=64, wrong=("exchange factor",))
    want, _ = floats.energy()
    lo, hi, *_ = rb.energy_interval(x)
    assert not lo < want < hi
    assert abs(number(x["R2"]) / number(run["R2"]) - 1) > 1e-2


def test_p_scaled(data, hint, run):
    """p times 1.01 is refused, even with the loose limit; p times 1.00003 passes that limit and every bound for p against rho grows."""
    def prove(factor, limit):
        scaled = hint | {"stars": [x + round(x * factor) for x in hint["stars"]]}
        g, _, a = rb.polynomial(fm.CR, scaled, energy.read(data).nq)
        return cuberoot.prove(run["rho"], g, a, m=64, limit=limit)
    with pytest.raises(core.Bad):
        prove(Fr(1, 100), LOOSE)
    with pytest.raises(core.Bad):
        prove(Fr(1, 10**4), cuberoot.LIMIT)
    new, old = (x.lists(Fr(0)) for x in (prove(Fr(3, 10**5), LOOSE), run["bounds"]))
    assert all(new[k][1] > old[k][1] for k in ("residual", "energy_square", "operator"))


def test_data_that_are_refused(data, hint):
    def refused(d, h):
        with pytest.raises(core.Bad):
            rb.setup(d, h, Fr(0))
    refused(data, hint | {"stars": hint["stars"][:-1]})                       # a star of waves of p is missing
    refused(data, hint | {"crystal": "hcp"})
    refused(data, hint | {"bits": 43})
    refused(data, hint | {"stars": [float(x) for x in hint["stars"]]})
    refused(data, hint | {"q": "19"})                                        # beyond the waves of the potential
    refused(data, hint | {"more": 1})
    fewer = copy.deepcopy(data)
    fewer["u"] = fewer["u"][..., :-1]                                        # a wave of the frame is missing
    refused(fewer, hint)
    fewer = copy.deepcopy(data)
    fewer["s"] = fewer["s"][..., :-1]                                        # a star of the trial density is missing
    refused(fewer, hint)
    with pytest.raises(core.Bad):
        rb.setup(data, hint, 0.0)
