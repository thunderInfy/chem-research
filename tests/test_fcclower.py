"""Tests of experiments/fcclower/check.py: a complete run on the small model of tests/test_rhfpsp_check.py (a deep, soft well, 8^3 grid), corrupted
certificates, formulas made wrong on purpose, and the ball quantities against floats.

The wrong formulas are put into the source text of the checker. On two waves, where the condition (S) is attained, each of them must accept
something false, and the right source must refuse it."""
import copy
import importlib.util
import itertools
import json
import shutil
import subprocess
import sys
import types
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest
from plain_imports import PlainImports

pytestmark = pytest.mark.xdist_group("fcclower")                # one process: the tests share a complete run of the checker
TESTS = Path(__file__).parent
HERE = TESTS.parent / "experiments" / "fcclower"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


with PlainImports():  # they import check.py of experiments/rhf3k
    make = load("fcclower_make_under_test", HERE / "make.py")
    small = load("fcclower_small_model", TESTS / "test_rhfpsp_check.py")
q, search, arb = make.check, make.search, make.check.arb
M, UNIT = small.M, small.UNIT


@pytest.fixture(scope="module")
def floats():
    return small.Floats(M).run()


@pytest.fixture(scope="module")
def draft(floats):
    rho = {tuple(G): round(x * 2**48) for G, x in zip(floats.G.tolist(), floats.rho) if G == sorted(map(abs, G), reverse=True) and any(G)}
    b = 0.03 - floats.levels((0, 0, 0), 0.5)[1][0]
    model = {"kind": "rhf-3d", "lattice": "fcc", "k": "full zone", "a_bohr": str(small.A), "pairs_per_cell": 1, "pseudopotential": small.PSP}
    return make.certificate(model, rho, M, [("0.5", f"{b:.3f}", 30, 90)], f"{floats.bottom - 0.03:.3f}", f"{floats.top + 0.02:.3f}",
                            {"c": 4, "E": 30, "F": 90}, small.WAVES, small.G2, 300, coarse=small.WAVES)


@pytest.fixture(scope="module")
def full(draft, tmp_path_factory):
    path, out = tmp_path_factory.mktemp("full") / "log", []
    return path, *q.check(draft, path, out=out.append), out


@pytest.fixture
def log(full, tmp_path):
    return shutil.copy(full[0], tmp_path / "log")


@pytest.fixture(scope="module")
def work(draft):
    return q.Work(draft)


def verdict(cert, path, only=None, **more):
    out = []
    return q.check(cert, path, only, out=out.append, **more)[0], "\n".join(map(str, out))


def changed(cert, value, *path):
    return small.changed(cert, value, "proof", *path)


def prepared(work, i, module=q):
    """What `strip` takes for orbit i: (moments, upper bound on Lambda)."""
    o, p = work.p.orbits[i], work.p
    x = work.vector(o.j, 1e-5)
    G, t = q.kpoint.waves(o.j, p.m, p.trial)
    top = work.pot.unit * (q.ball(q.kpoint.residual(work.pot, o.j, p.m, G, t, x)[1]) + q.ball(work.pot.delta))
    return G, t, x, top


def tightest(cert):
    """The orbit that limits eta: with 10% more, the float form of the lemma fails there."""
    work = q.Work(cert)
    values = []
    for i, o in enumerate(work.p.orbits):
        _, _, x, top = prepared(work, i)
        values.append(q.slack(work.lemma(o, x, top)["eta"], work.v))
    return int(np.argmin(values)), values


# --- the energy -------------------------------------------------------------------------------------------------------------------

def test_a_complete_run_gives_a_lower_bound_close_to_the_float_energy(floats, full):
    _, result, L, out = full
    assert result == "PROVEN", out[-3:]
    assert 0 < floats.energy - float(L) < 0.02


@pytest.fixture
def replay(full, draft):
    """Work whose results are those of the complete run: to the checker they are computed in this run, and it takes no time."""
    log = q.Log(full[0], q.key(draft))
    log.file.close()

    class Replay(q.Work):
        def kinetic(self, a):
            return log.get("kinetic", str(a))["out"]

        def one_k(self, orbit):
            i = next(i for i, o in enumerate(self.p.orbits) if o is orbit)
            return log.get(*self.tasks()[1][i])["out"]

    return Replay


def test_claims(draft, full, replay, tmp_path):
    """The verdict on a claim names the claim; PROVEN is about the number that was computed."""
    L = full[2]
    low = q.psp.decimal(L, 10)
    for claim, expected in ((low, "VERIFIED"), (str(L + Fr(1, 10**6)), "UNKNOWN"), ("1e3", "UNKNOWN")):
        result, out = verdict({**draft, "E_low": claim}, tmp_path / claim.replace("/", "_"), make=replay)
        assert result == expected
        lines = [line for line in out.splitlines() if line.startswith(("PROVEN", "VERIFIED", "UNKNOWN"))]
        assert len(lines) == 2 and lines[0].startswith(f"PROVEN   E_inf >= {low} Ry per cell")
        assert lines[1].startswith(f"{expected}: the claim in the certificate, E_inf >= {claim} Ry per cell") and f"the number proven above, {low}" in lines[1]


def test_a_pilot_gives_no_energy(draft, full, log, tmp_path):
    n = len(draft["proof"]["orbits"])
    for path, computed in ((tmp_path / "new", 1), (log, 0)):
        result, out = verdict(draft, path, [0])
        assert result == "UNKNOWN" and "E_inf >=" not in out and "PROVEN" not in out
        assert out.splitlines()[-1] == (f"UNKNOWN: only 1 of {n} orbits was asked for ({computed} computed in this run, {1 - computed} taken from the log): "
                                        "no bound")


def command(*args):
    return subprocess.run([sys.executable, HERE / "check.py", *map(str, args)], capture_output=True, text=True)


def test_exit_codes(draft, full, log, tmp_path):
    """0 only for a bound that this run computed; 1 for a pilot and for a bound with results from the log; 2 for what cannot be used."""
    cert = tmp_path / "cert.json"
    cert.write_text(json.dumps(draft))
    for args, code, last in ((("pilot", cert, log, 0), 1, "UNKNOWN: only 1 of "), (("run", cert, log), 1, "UNKNOWN: ")):
        done = command(*args)
        assert done.returncode == code and done.stdout.splitlines()[-1].startswith(last) and "PROVEN" not in done.stdout, done.stdout + done.stderr
    assert command("pilot", cert, log).returncode == 2
    cert.write_text("{}")
    assert command("run", cert, log).returncode == 2


@pytest.mark.parametrize("verdict_, code", [("PROVEN", 0), ("VERIFIED", 0), ("UNKNOWN", 1)])
def test_exit_code_of_each_verdict(draft, tmp_path, monkeypatch, verdict_, code):
    (tmp_path / "cert.json").write_text(json.dumps(draft))
    monkeypatch.setattr(sys, "argv", ["check.py", "run", str(tmp_path / "cert.json"), "log"])
    monkeypatch.setattr(q, "check", lambda *args, **more: (verdict_, None))
    with pytest.raises(SystemExit) as end:
        q.main()
    assert end.value.code == code


# --- the log ------------------------------------------------------------------------------------------------------------------------

def test_a_log_is_used_again_but_not_for_other_parameters(draft, full, log, monkeypatch):
    calls, real = [], q.Work.one_k
    monkeypatch.setattr(q.Work, "one_k", lambda self, orbit: calls.append(orbit.j) or real(self, orbit))
    n = len(draft["proof"]["orbits"]) + len(draft["proof"]["kinetic"])
    for old, cert in ((n, draft), (n - 1, changed(draft, draft["proof"]["orbits"][1]["strip"]["u"] + "1", "orbits", 1, "strip", "u"))):
        result, out = verdict(cert, log)
        assert result == "UNKNOWN" and "PROVEN" not in out
        assert f"results from an existing log, not computed again: {old}; computed in this run: {n - old}" in out
        assert out.splitlines()[-1].startswith(f"UNKNOWN: {old} of {n} results (one for each orbit and each pair (a, b)) were taken from the log")
    assert calls == [tuple(draft["proof"]["orbits"][1]["j"])]                  # one orbit has new parameters: only that one is computed


def rewritten(path, change):
    """The rows of a log changed, each with its public checksum computed again."""
    lines = []
    for raw in Path(path).read_text().splitlines():
        line = json.loads(raw)
        line.pop("seal")
        change(line)
        lines.append(json.dumps({**line, "seal": q.psp.seal(line)}))
    Path(path).write_text("\n".join(lines) + "\n")


def test_one_result_from_the_log_is_enough_to_lose_the_verdict(draft, full, log, replay):
    """Also if it is the one of a pair (a, b), and also if the claim would hold."""
    rows = Path(log).read_text().splitlines()
    for kind in ("kinetic", "k"):
        Path(log).write_text(next(r for r in rows if json.loads(r)["task"][0] == kind) + "\n")
        result, out = verdict({**draft, "E_low": "-1e3"}, log, make=replay)
        assert result == "UNKNOWN" and "PROVEN" not in out and "VERIFIED" not in out
        assert out.splitlines()[-1].startswith("UNKNOWN: 1 of ") and "this rests on the log too" in out.splitlines()[-1]


def test_a_forged_result_with_a_new_checksum_is_never_proven(draft, full, log):
    """The example of the second reader, l = Lambda = 100000 Ry at one orbit, gave PROVEN and a false bound. Now it is above U and refused.
    A forged level below U is not found: this is why nothing with results from the log is proven."""
    def forge(value):
        def change(line):
            if line["task"][0] == "k" and line["task"][1]["j"] == [0, 0, 0]:
                line["out"].update(l=value, top=value)
        return change

    rewritten(log, forge("100000"))
    result, out = verdict(draft, log)
    assert result == "UNKNOWN" and "E_inf >=" not in out and "above U" in out.splitlines()[-1]
    rewritten(log, forge(draft["proof"]["U"]))
    result, out = verdict(draft, log)
    assert result == "UNKNOWN" and "PROVEN" not in out and "a changed result with a new checksum is not found" in out.splitlines()[-1]


def test_two_results_for_one_task_are_refused(draft, log):
    """Also if the second one has the names inside its task in another order: the checksum does not see that."""
    text = Path(log).read_text()
    last = json.loads(text.splitlines()[-1])
    turned = json.loads(json.dumps(last))
    turned["task"][1]["strip"] = dict(reversed(turned["task"][1]["strip"].items()))
    assert json.dumps(turned) != json.dumps(last)
    for line in (last, turned):
        Path(log).write_text(text + json.dumps(line) + "\n")
        result, out = verdict(draft, log)
        assert result == "UNKNOWN" and "two results for one task" in out


def test_a_result_with_its_names_in_another_order_is_used(draft, full, log, monkeypatch):
    monkeypatch.setattr(q.Work, "one_k", lambda self, orbit: pytest.fail("computed again"))
    rewritten(log, lambda line: line["task"][0] == "k" and line["task"][1].update(strip=dict(reversed(line["task"][1]["strip"].items()))))
    assert "computed in this run: 0" in verdict(draft, log)[1]


def test_the_output_says_what_the_slack_is(full):
    out = "\n".join(map(str, full[3]))
    assert "slack: 1 minus the left side of (S) over P_0. A float diagnostic: relative, not in Ry, not certified\n" in out
    line, = (x for x in out.splitlines() if "smallest slack in (S)" in x)
    assert line.endswith("(float, relative, not certified)")


# --- corrupted certificates -------------------------------------------------------------------------------------------------------

def test_the_grid_must_be_complete(draft, full, log):
    rows = draft["proof"]["orbits"]
    size = rows[3]["size"]
    for bad in (rows[:-1], rows[1:], rows + [rows[2]], rows[:2] + [rows[1]] + rows[3:], [{**r, "size": size + (i == 3)} for i, r in enumerate(rows)],
                [{**r, "size": size - (i == 3)} for i, r in enumerate(rows) if size > 1 or i != 3]):
        result, out = verdict(changed(draft, bad, "orbits"), log)
        assert result == "UNKNOWN", out


def test_lower_end_itself_needs_every_orbit(draft, full, work):
    log = q.Log(full[0], q.key(draft))
    log.file.close()
    results = [log.get(*t)["out"] for t in work.tasks()[1]]
    assert q.lower_end(work.p, work.pot, results)[0] == full[2]
    with pytest.raises(q.NotProven):
        q.lower_end(work.p, work.pot, results[:-1])
    p = copy.copy(work.p)
    p.orbits = p.orbits[:-1]
    with pytest.raises(q.NotProven):
        q.lower_end(p, work.pot, results[:-1])


def test_ten_percent_more_strip_is_refused_at_the_tight_orbit(draft, tmp_path):
    i, values = tightest(draft)
    assert 0 < values[i] < 0.1
    more = changed(draft, str(Fr(draft["proof"]["eta"]) * Fr(11, 10)), "eta")
    result, out = verdict(more, tmp_path / "log", [i])
    assert result == "UNKNOWN" and "eta: " in out


@pytest.mark.parametrize("where", [("mu",), ("orbits", 0, "strip", "mu")])
def test_a_wrong_mu_is_refused(draft, floats, tmp_path, where):
    nu = float(draft["proof"]["nu"])
    for mu in (floats.top - 0.05, floats.levels((0, 0, 0))[1][0] + 1e-3, nu - 1e-3, nu + 0.01):     # below the level, just above it, just below nu, above nu
        result, out = verdict(changed(draft, f"{mu:.6f}", *where), tmp_path / f"log{mu}", [int(np.argmax([sum(r["j"]) == 0 for r in draft["proof"]["orbits"]]))])
        assert result == "UNKNOWN" and ("energy: " if where == ("mu",) else "eta: ") in out, (mu, out)


@pytest.mark.parametrize("name, value", [("sigma", "0"), ("sigma", "1.01"), ("u", "0"), ("u", "-1"), ("u", "0.0001"), ("a", "0.6"), ("a", "0.4")])
def test_wrong_parameters_of_the_lemma_are_refused(draft, tmp_path, name, value):
    for part in ("strip", "energy"):
        assert verdict(changed(draft, value, "orbits", 0, part, name), tmp_path / part, [0])[0] == "UNKNOWN"


def test_wrong_constants_are_refused(draft, floats, tmp_path):
    b = draft["proof"]["kinetic"][0]["b"]
    assert "kinetic" in verdict(changed(draft, str(Fr(b) - Fr(1, 10)), "kinetic", 0, "b"), tmp_path / "b", [0])[1].split("NOT PROVEN")[1]
    assert verdict(changed(draft, f"{floats.bottom + 0.3:.3f}", "nu"), tmp_path / "nu", [0, 1, 2, 3])[0] == "UNKNOWN"
    assert verdict(changed(draft, f"{floats.top - 0.2:.3f}", "U"), tmp_path / "U", [0])[0] == "UNKNOWN"


def test_a_changed_coefficient_changes_the_bound_downwards(draft, full, floats, tmp_path):
    """rho is a trial density: any one gives a lower bound, a worse one a lower L. The old results must not be used for it."""
    name = max(draft["proof"]["rho"]["coefficients"], key=lambda G: abs(draft["proof"]["rho"]["coefficients"][G]))
    value = draft["proof"]["rho"]["coefficients"][name]
    other = changed(draft, value + 2**48 // 50, "rho", "coefficients", name)
    path = shutil.copy(full[0], tmp_path / "log")
    out = []
    result, L = q.check(other, path, out=out.append)
    assert any("not used" in line for line in out)
    assert result == "UNKNOWN" or float(L) < float(full[2]) - 1e-5


@pytest.mark.parametrize("spoil", [
    lambda c: c.pop("model"), lambda c: c.update(extra=1), lambda c: c["proof"].pop("eta"), lambda c: c["proof"].update(eta=0.1),
    lambda c: c["proof"].update(eta="0"), lambda c: c["proof"].update(eta="-0.1"), lambda c: c["proof"].update(far=10), lambda c: c["proof"].update(orbits=[]),
    lambda c: c["proof"]["orbits"][0].pop("energy"), lambda c: c["proof"]["orbits"][0]["energy"].update(mu="0"), lambda c: c["proof"].update(kinetic=[]),
    lambda c: c["proof"]["orbits"][0].update(size=True), lambda c: c["proof"].update(kinetic=c["proof"]["kinetic"] * 2)])
def test_malformed(draft, spoil):
    cert = copy.deepcopy(draft)
    spoil(cert)
    with pytest.raises((ValueError, KeyError, TypeError)):
        q.parse(cert)


def test_a_name_given_twice_is_malformed(tmp_path):
    (tmp_path / "c.json").write_text('{"proof": 1, "proof": 2}')
    with pytest.raises(ValueError):
        q.read(tmp_path / "c.json")


# --- balls against floats -----------------------------------------------------------------------------------------------------------

def compare(work, i, tolerance):
    """The terms of the lemma at one orbit against dense floats written here and against the estimator of ../rhfstrip."""
    o, p, h, v = work.p.orbits[i], work.p, float(work.h.mid()), float(work.v.mid())
    G, t, x, top = prepared(work, i)
    unit, w = float(work.pot.unit.mid()), x / np.linalg.norm(x.astype(float))
    K = unit**0.5 * (G + np.array(o.j) / p.m)
    T, mean = (K**2).sum(1), w**2 @ K
    lemma, ab = work.lemma(o, x, top), [np.array(c) for c in zip(*sorted((float(a), float(b)) for a, (b, *_) in p.pairs.items()))]
    point = make.float_point(work.pot, None, o.j, p.m, x, p.trial)
    for name, vv, c in (("eta", v, o.strip), ("zero", 0.0, o.strip), ("energy", 0.0, o.energy)):
        s, (mu, a, sigma, u) = lemma[name], (float(c[k]) for k in ("mu", "a", "sigma", "u"))
        b = np.interp(a, *ab)
        alpha1 = sigma * a - h / u**0.5
        alpha0 = (1 - sigma) * float(p.nu) - sigma * b - mu - vv - h * u**0.5
        P0 = mu - float(top.mid()) + vv - h * h
        gram = 4 * np.einsum("ni,nj,n->ij", K - mean, K - mean, w**2 / (alpha0 + alpha1 * T))
        assert [float(y.mid()) for y in (s.alpha0, s.alpha1, s.P0, s.real)] == pytest.approx([alpha0, alpha1, P0, 2 * h * np.linalg.norm(mean)], abs=1e-9)
        got = np.array([[float(s.gram[min(i, k), max(i, k)].mid()) for k in range(3)] for i in range(3)])
        extra = np.linalg.eigvalsh(got - gram)
        assert -1e-9 < extra[0] and extra[-1] < tolerance * np.linalg.eigvalsh(gram)[-1]          # shells at their lower edge: above, and not by much
        assert s.alpha1 >= 0 and q.slack(s, work.v if vv else arb(0)) == pytest.approx(
            search.margin(point, (mu, alpha1, a, u, 1.0, 1.0), h, vv, float(p.nu), ab, level=3), abs=tolerance)


def test_lemma_against_floats_in_the_small_model(work):
    for i in range(0, len(work.p.orbits), 5):
        compare(work, i, 0.1)


def test_bounds_on_the_levels_against_dense_diagonalisation(draft, full, floats, work):
    log = q.Log(full[0], q.key(draft))
    log.file.close()
    for i, o in enumerate(work.p.orbits):
        out, level = log.get(*work.tasks()[1][i])["out"], floats.levels(tuple(x / M for x in o.j))[1][0]
        assert float(Fr(out["l"])) - 1e-3 < level < float(Fr(out["top"])) + 1e-3 and Fr(out["l"]) <= Fr(out["top"])


def test_covering_radius():
    m = 5
    B = np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]]) / m
    near = np.array(list(itertools.product(range(-3, 4), repeat=3))) @ B
    distance = lambda k: np.sqrt(((near - k)**2).sum(1)).min()
    rng, h = np.random.default_rng(0), float(q.covering_radius(arb(1), m).mid())
    assert distance(np.array([1, 0.5, 0]) / m) == pytest.approx(h)             # the deepest hole of the bcc lattice: attained
    assert all(distance(rng.random(3) @ B) <= h + 1e-12 for _ in range(3000))


def test_the_box_holds_the_levels_in_the_strip(draft, floats, work):
    p, h, eta = work.p, float(work.h.mid()), float(work.p.eta)
    mu = max(p.mu, *(o.strip["mu"] for o in p.orbits))
    half = float(q.box(p.pairs, work.h, q.ball(p.eta), q.ball(mu)).mid())
    (a, (b, *_)), = p.pairs.items()
    A_, B_ = float(a), float(b) + eta**2
    centre, rng, found = (float(mu) - B_ - h * h / A_) / 2, np.random.default_rng(1), []
    for o in p.orbits[::6]:
        G = small.lattice(floats.cut, np.array(o.j) / M)
        H0 = floats.table(floats.v + small.KAPPA * floats.rho / np.maximum(floats.n2, 1))[tuple(np.moveaxis(G[:, None] - G[None], 2, 0))]
        for _ in range(5):
            x, y = rng.normal(size=(2, 3))
            z = h * x / np.linalg.norm(x) + 1j * eta * y / np.linalg.norm(y)
            levels = np.linalg.eigvals(H0 + np.diag(((UNIT**0.5 * (G + np.array(o.j) / M) + z)**2).sum(1)))
            below = levels[levels.real < float(mu)]
            assert len(below) == 1                                             # what the lemma says
            found.append(abs(below[0] - centre))
    assert max(found) <= half


# --- wrong formulas ------------------------------------------------------------------------------------------------------------------

def mutant(old, new):
    """The checker with one piece of its source replaced."""
    text = (HERE / "check.py").read_text()
    assert text.count(old) == 1, "the source has changed: adapt the test"
    module = types.ModuleType("fcclower_mutant")
    module.__file__ = str(HERE / "check.py")
    exec(compile(text.replace(old, new), "mutant", "exec"), module.__dict__)
    return module


class Two:
    """Two waves, K = (1, 0, z) and (-1, 0, z), coupling -w: levels |K|^2 -+ w at k0. unit = 1. For y along x and h = 0, (S) is attained."""
    z, w, a = 3, Fr(1, 2), Fr(1, 2)

    def __init__(self):
        self.G, self.t = np.array([[1, 0, self.z], [-1, 0, self.z]]), np.array([10, 10])
        self.top, self.nu = 10 - self.w, 10 + self.w
        self.b = self.w - (1 - self.a) * 10                                    # (1 - a)|K|^2 + W >= -b
        self.moments = q.moments((0, 0, 0), 1, self.G, self.t, np.array([1, 1]))

    def accepts(self, module, h, v, mu, sigma=Fr(0), u=Fr(10)):
        try:
            module.strip(arb(1), q.ball(h), self.moments, q.ball(self.top), self.nu, q.ball(v), mu, self.a, self.b, sigma, u)
            return True
        except Exception as e:
            assert type(e).__name__ == "NotProven", e
            return False

    def form(self, zeta, mu):
        """Smallest value of Re <(P - Q) y, (H - mu) y> with sign: positive where the lemma's conclusion holds by its own argument."""
        H = np.diag(((self.G + zeta)**2).sum(1)) - float(self.w) * np.array([[0, 1], [1, 0]]) - float(mu) * np.eye(2)
        F = np.array([[0, -1], [-1, 0]]) @ H                                   # 1 - 2 P with P on (1, 1)/sqrt 2
        return np.linalg.eigvalsh((F + F.conj().T) / 2)[0]

    def largest(self, module, h, mu, **more):
        lo, hi = Fr(0), Fr(1)
        for _ in range(30):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if self.accepts(module, h, mid**2, mu, **more) else (lo, mid)
        return lo


def test_the_strip_is_attained_and_a_flipped_sign_of_eta2_is_caught():
    two = Two()
    mu, y = two.top + Fr(7, 20), np.array([1.0, 0, 0])
    eta = two.largest(q, 0, mu)
    assert eta > Fr(1, 20) and abs(two.form(1j * float(eta) * y, mu)) < 1e-7   # sharp
    for old, new in (("- mu_ - v - h * u_.sqrt()", "- mu_ + v - h * u_.sqrt()"), ("weights = [4 * unit", "weights = [2 * unit"),
                     ("P0 = mu_ - top + v", "P0 = mu_ - top + 2 * v")):
        wrong = two.largest(mutant(old, new), 0, mu)
        assert wrong > eta and two.form(1j * float(wrong) * y, mu) < -1e-4, new
        assert not two.accepts(q, 0, wrong**2, mu)


def test_the_real_shift_is_needed():
    two, h, up = Two(), Fr(1, 100), np.array([0, 0, 0.01])
    more = {"sigma": h * Fr(3163, 5000), "u": Fr(10)}                          # alpha_1 = sigma/2 - h/sqrt(10) >= 0, hardly more
    more["sigma"] = Fr(64, 10000)
    mu = two.top + Fr(5, 100)                                                  # the level moves up by 2 h z = 0.06
    assert not two.accepts(q, h, 0, mu, **more)
    assert two.accepts(mutant("room = P0 - real", "room = P0"), h, 0, mu, **more) and two.form(up, mu) < -1e-3
    mu = two.nu - Fr(5, 100)                                                   # and the upper level down by as much
    assert not two.accepts(q, h, 0, mu, **more)
    assert two.accepts(mutant("- mu_ - v - h * u_.sqrt()", "- mu_ - v"), h, 0, mu + Fr(1, 100), **more) and two.form(-up, mu + Fr(1, 100)) < -1e-3


def test_what_the_right_source_accepts_holds():
    two, rng, number = Two(), np.random.default_rng(3), 0
    for _ in range(300):
        h, mu = Fr(int(rng.integers(0, 40)), 1000), two.top + Fr(int(rng.integers(1, 100)), 100) * 2 * two.w
        sigma, u = Fr(int(rng.integers(0, 300)), 5000), Fr(int(rng.integers(5, 20)))
        eta = two.largest(q, h, mu, sigma=sigma, u=u)
        if eta:
            number += 1
            for _ in range(20):
                x, y = rng.normal(size=(2, 3)) * [1, 0.2, 1]
                assert two.form(float(h) * x / np.linalg.norm(x) + 1j * float(eta) * y / np.linalg.norm(y), mu) > -1e-9
    assert number > 50


# --- the certificate for helium ---------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def helium():
    cert = q.read(HERE / "certificates" / "helium-26.json")
    return cert, q.Work(changed(cert, make.COARSE, "trial"))                   # vectors at 150 Ry: seconds instead of minutes, same formulas


def test_helium_lemma_against_floats(helium):
    cert, work = helium
    q.psp.complete([(o.j, o.size) for o in work.p.orbits], 26)
    for i in (0, len(work.p.orbits) // 2, len(work.p.orbits) - 1):
        compare(work, i, 0.05)


TIGHT = 482                                                                    # the orbit with the smallest slack of (S) in the pilot


def test_corrupted_helium_certificates_are_refused_at_the_tight_orbit(helium):
    cert, work = helium
    proof, mu = cert["proof"], Fr(cert["proof"]["orbits"][TIGHT]["strip"]["mu"])
    x, top = prepared(work, TIGHT)[2:]                                         # the vector does not depend on what is changed below

    def reason(value, *where):
        other = q.Work(changed(changed(cert, make.COARSE, "trial"), value, *where))
        try:
            other.lemma(other.p.orbits[TIGHT], x, top)
        except q.NotProven as e:
            return str(e)
        return "accepted"

    assert reason(proof["eta"], "eta") == "accepted"                           # so each refusal below comes from the change alone
    assert reason(str(Fr(proof["eta"]) * Fr(11, 10)), "eta").startswith("eta: ")
    for wrong in (mu - Fr(1, 20), mu + Fr(1, 20)):
        assert reason(str(wrong), "orbits", TIGHT, "strip", "mu").startswith("eta: ")
    for wrong in ("-0.1", "0.6"):
        assert reason(wrong, "mu").startswith("energy: ")


@pytest.mark.parametrize("spoil", ["missing", "twice", "weight"])
def test_an_incomplete_helium_grid_is_refused_before_any_work(helium, tmp_path, spoil):
    rows = helium[0]["proof"]["orbits"]
    row = rows[TIGHT]
    bad = {"missing": rows[:TIGHT] + rows[TIGHT + 1:], "twice": rows + [row],
           "weight": rows[:TIGHT] + [dict(row, size=row["size"] + 1)] + rows[TIGHT + 1:]}[spoil]
    result, out = verdict(changed(helium[0], bad, "orbits"), tmp_path / "log")
    assert result == "UNKNOWN", out
    assert not (tmp_path / "log").exists() or not (tmp_path / "log").read_text()
