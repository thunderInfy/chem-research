"""experiments/explicit/check.py: the integer products, the cells and the bound for one orbit against direct sums on small grids, small runs from
the maker to the answer, and certificates that must be refused."""

import importlib.util
import json
import re
import shutil
import subprocess
import sys
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "experiments/explicit" / file)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


maker, state = load("explicit_make", "make.py"), load("explicit_state_exact", "state.py")
LOADER = maker.loader()
check = LOADER.get("explicit/check.py")
RHO = {"fcc-helium": ROOT / "experiments/rhfpsp/certificates/helium-40.json", "hcp-helium": ROOT / "experiments/rhfhcp/rho.json"}
SMALL = {"fcc-helium": ((2, 2, 2), 60, "3/2"), "hcp-helium": ((2, 2, 2), 40, "3/4")}
LOW = {"fcc-helium": -1.40586310, "hcp-helium": -2.81189987}                  # certified
NAMES = pytest.mark.parametrize("name", RHO)
REFUSED = r"\((cert|model|Z4b|orbit-\d|t>0|moments|file|X-N|Cholesky|G>0|log)\)|NotProven"


@cache
def model(name):
    return check.helium_fcc(RHO[name].read_bytes()) if name == "fcc-helium" else check.helium_hcp(RHO[name].read_bytes())


@pytest.fixture(autouse=True)
def precision_and_models(monkeypatch):
    check.ctx.prec = check.core.PREC
    monkeypatch.setattr(check, "MODELS", {name: lambda data, name=name: model(name) for name in RHO})


# --- the cells ------------------------------------------------------------------------------------------------------------------------------

def folded(crystal, m, x):
    """The points x (primitive coordinates, in steps of the grid m) moved into the Voronoi cell: all nearest images, with their squared lengths."""
    A = np.array([[float(v) for v in row] for row in crystal.A]) / np.outer(m, m)
    shifts = np.array(list(product(range(-2, 3), repeat=3)))
    images = x[:, None] - np.rint(x)[:, None] + shifts
    norms = np.einsum("abi,ij,abj->ab", images, A, images)
    return images, norms


@NAMES
def test_moments_of_the_cells(name):
    crystal, m = model(name).crystal, {"fcc-helium": (5, 5, 5), "hcp-helium": (4, 4, 3)}[name]
    cell = check.voronoi(crystal, m)
    x = np.random.default_rng(3).uniform(size=(60000, 3))
    images, norms = folded(crystal, m, x)
    y = images[np.arange(len(x)), norms.argmin(1)] / m
    frame = np.array(cell.frame, float)
    s = y @ np.linalg.inv(frame)                                              # y = sum s_j f_j
    for i, k in product(range(3), repeat=2):
        assert np.mean(s[:, i]**2 * s[:, k]**2) == pytest.approx(float(cell.mu4[i, k]), rel=.03)
        assert abs(np.mean(s[:, i] * s[:, k]) - (i == k) * float(cell.mu2[i])) < .02 * float(max(cell.mu2))


def test_moments_are_those_of_the_note():
    cell = check.voronoi(model("fcc-helium").crystal, (1, 1, 1))
    assert cell.mu2[0] == state.octahedron((2, 0, 0)) and cell.mu4[1, 1] == state.octahedron((0, 4, 0)) and cell.mu4[0, 2] == state.octahedron((2, 0, 2))


@pytest.mark.parametrize("name, m", [("fcc-helium", (4, 4, 5)), ("hcp-helium", (4, 3, 2))])
def test_other_cells_are_refused(name, m):
    with pytest.raises(check.NotProven, match="moments"):
        check.voronoi(model(name).crystal, m)


# --- one orbit against direct sums ----------------------------------------------------------------------------------------------------------

class Small:
    """One k_0 with a small basis. The cell is replaced by the points of a finer grid in it: their moments are exact and their averages finite sums."""

    def __init__(self, name, n=(0, 0, 1), m=(2, 2, 2), trial=18, steps=5):
        self.model, self.n, self.trial = model(name), n, trial
        self.crystal, self.grid = self.model.crystal, check.zone.Grid(self.model.crystal, m)
        shape = check.voronoi(self.crystal, m)
        points = np.array(list(product(range(steps), repeat=3)))
        images, norms = folded(self.crystal, m, points / steps)
        inverse = check.crystals.inverse(shape.frame)
        self.points = []                                                      # (s, weight)
        for x, r in zip(images, norms):
            near = np.flatnonzero(r < r.min() + 1e-9)
            for y in x[near]:
                y = [F(round(v * steps), steps * a) for v, a in zip(y, m)]
                self.points.append(([sum(y[i] * inverse[i][j] for i in range(3)) for j in range(3)], F(1, len(near) * len(points))))
        mean = lambda f: sum(w * f(s) for s, w in self.points)
        assert mean(lambda s: 1) == 1
        assert all(mean(lambda s: s[i] * s[k]) == 0 for i, k in ((0, 1), (0, 2), (1, 2)))
        assert all(mean(lambda s: s[i]**2 * s[j] * s[k]) == 0 for i in range(3) for j, k in ((0, 1), (0, 2), (1, 2)))
        self.cell = check.Cell(shape.frame, shape.metric, tuple(mean(lambda s: s[i]**2) for i in range(3)),
                               {(i, k): mean(lambda s: s[i]**2 * s[k]**2) for i in range(3) for k in range(3)})
        self.z = self.grid.z(n)
        self.j, self.m, _ = self.crystal.point(self.z)
        self.waves, self.t2 = self.crystal.lattice.waves(self.j, self.m, trial)
        self.P = self.crystal.primitive(self.waves)
        solver = maker.Solver(self.model, self.cell, trial)
        self.Z = maker.integers(solver.columns(self.z)[0]).astype(np.int64)

        # everything again, in dense floats
        A, frame = np.array(self.crystal.A, float), np.array(shape.frame, float)
        K = self.P + np.array(self.z, float)
        self.T, self.D = np.einsum("ai,ij,aj->a", K, A, K), K @ A @ frame.T
        W = {tuple(g): float(w) / 2**44 for g, w in zip(self.crystal.primitive(self.model.pot.G).tolist(), self.model.pot.W)}
        self.W = np.array([[W.get(tuple(a - b), 0.) for b in self.P] for a in self.P])
        self.H = self.W + np.diag(self.T)

    def one(self, cutoff, t=F(3, 2), **change):
        return check.one_orbit(self.model, change.get("cell", self.cell), self.grid, cutoff, self.n, change.get("Z", self.Z), self.trial, t)

    def projectors(self):
        """The state that the checker bounds, at the points of the cell."""
        N, metric = self.model.N, np.array(self.cell.metric, float)
        X = self.Z.reshape(4, N, -1).astype(float)
        Q = np.linalg.qr(X[0].T)[0]
        X[1:] -= X[1:] @ Q @ Q.T                                              # as the note and the checker: Y_j without its part along X
        for s, w in self.points:
            s = np.array(s, float)
            Q = np.linalg.qr((X[0] + np.einsum("j,jan->an", s, X[1:])).T)[0]
            yield float(w), self.H + np.diag(2 * self.D @ s + s**2 @ metric), Q @ Q.T

    def density(self, P, cutoff):
        """2 sum_K P(K + D, K), folded, and the part outside the cutoff, not folded: norms^2 of it without kappa."""
        D = (self.P[:, None] - self.P[None]).reshape(-1, 3)
        D, at = np.unique(D, axis=0, return_inverse=True)
        total = np.zeros(len(D))
        np.add.at(total, at.ravel(), 2 * P.ravel())
        triples = D @ np.array(self.crystal.B, np.int64)
        where = check.zone.locate(cutoff.G, triples)
        folded = np.zeros(len(cutoff.orbits))
        np.add.at(folded, cutoff.orbit[where[where >= 0]], (cutoff.sign[where[where >= 0]] * total[where >= 0]))
        out = (where < 0) & D.any(1)
        norms, d = self.crystal.norms(triples[out])
        return np.where(cutoff.zero, 0, folded / np.array(cutoff.sizes, float)), float((total[out]**2 * d / norms).sum()), abs(total[out]).max(initial=0)


@cache
def small(name):
    return Small(name)


@cache
def cutoff(name, cut):
    return check.zone.Cutoff(model(name).crystal, cut, model(name).rho if cut == model(name).pot.g2 else {})


@NAMES
def test_exact_products(name):
    a = small(name)
    G, H, T, D = check.grams(a.crystal, a.model.pot, a.cell, a.waves, a.t2, a.z, a.m**2, a.Z)
    Z, floats = a.Z.astype(float), lambda M: np.array([[float(M[i, k].mid()) for k in range(M.ncols())] for i in range(M.nrows())])
    size = 2.0**56
    assert np.allclose(floats(G), Z @ Z.T, atol=1e-10 * size)
    assert np.allclose(floats(T), Z * a.T @ Z.T, atol=1e-10 * size)
    assert np.allclose(floats(H), Z @ a.H @ Z.T, atol=1e-10 * size)
    for j in range(3):
        assert np.allclose(floats(D[j]), Z[:a.model.N] * a.D[:, j] @ Z.T, atol=1e-10 * size)


@NAMES
def test_energy_of_one_orbit(name):
    """<Tr H P> <= the bound, and the difference is of order 6 in the step: at the same k_0 half the step makes it more than 2^5 times smaller."""
    total = lambda out: sum(float(F(out[x])) for x in ("level", "second", "fourth"))
    c, gaps = cutoff(name, model(name).pot.g2), []
    for a in small(name), Small(name, n=(0, 0, 2), m=(4, 4, 4)):
        true = sum(w * np.trace(H @ P) for w, H, P in a.projectors())
        gaps.append(total(a.one(c)) - true)
    assert 0 < 32 * gaps[1] < gaps[0]
    wrong = a.Z.copy()
    wrong[a.model.N:] *= -1
    assert total(a.one(c, Z=wrong)) - true > 100 * gaps[1]                    # a valid bound, but the order is lost
    point = check.Cell(a.cell.frame, a.cell.metric, tuple(v / 10**9 for v in a.cell.mu2), {k: v / 10**18 for k, v in a.cell.mu4.items()})
    assert abs(total(a.one(c, cell=point)) - true) > 10 * gaps[1]             # the second order is seen at all


@NAMES
def test_correctors_with_a_part_along_X(name):
    """The state of the note is made from the Y_j with their part along X taken off. So Y_j + X c_j gives the same state and the same bound; the
    span of X + sum s_j (Y_j + X c_j), with nothing taken off, is another state."""
    a, b, N = small(name), Small(name), model(name).N
    for j in range(1, 4):
        b.Z[j * N:(j + 1) * N] += (np.eye(N, dtype=np.int64) * (2 * j - 3) + 1) @ a.Z[:N]
    c = cutoff(name, model(name).pot.g2)
    total = lambda out: sum(float(F(out[x])) for x in ("level", "second", "fourth"))
    true = [sum(w * np.trace(H @ P) for w, H, P in x.projectors()) for x in (a, b)]
    assert total(b.one(c)) == pytest.approx(total(a.one(c)), abs=1e-9) and total(a.one(c)) > true[0]
    assert true[1] == pytest.approx(true[0], abs=1e-9)


@NAMES
@pytest.mark.parametrize("cut", ["full", 24])
def test_density_of_one_orbit(name, cut):
    """|<rho_P> - rho_2| <= rest, with rho_2 = the values inside; the part outside is bounded by `far`, the largest coefficient there by `tail`."""
    a = small(name)
    c, kappa = cutoff(name, model(name).pot.g2 if cut == "full" else cut), float(a.model.kappa.mid())
    out = a.one(c)
    mean = sum(w * P for w, _, P in a.projectors())
    values, _, _ = a.density(mean, c)
    mine = [F(v, 2**60) for v in out["values"]]
    square = lambda x: kappa * float(c.square([F(float(v)) for v in x]))
    error, rest = square(values - np.array([float(v) for v in mine]))**.5, float(F(out["rest"]))
    assert 1e-9 < error <= rest < 100 * error
    N, X = a.model.N, a.Z.reshape(4, a.model.N, -1).astype(float)
    S = check.core.Averages(N, *check.grams(a.crystal, a.model.pot, a.cell, a.waves, a.t2, a.z, a.m**2, a.Z), a.cell.metric, a.cell.mu2, a.cell.mu4).matrix()
    S = np.array([[float(S[i, k].mid()) for k in range(4 * N)] for i in range(4 * N)])
    P2 = X.reshape(4 * N, -1).T @ S @ X.reshape(4 * N, -1)
    again, far, top = a.density(P2, c)
    assert np.allclose(again, [float(v) for v in mine], atol=1e-6)            # what is off the diagonal is in `rest` and `tail`
    assert (cut == "full") == (far == 0)
    assert float(F(out["far"])) == pytest.approx((kappa * far)**.5, rel=1e-3, abs=1e-12)
    assert float(F(out["tail"])) >= top * (1 - 1e-6)


# --- runs -----------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="session")
def made(tmp_path_factory):
    @cache
    def make(name):
        folder = tmp_path_factory.mktemp(name)
        m, trial, t = SMALL[name]
        with check.ctx.workprec(check.core.PREC):
            return maker.make(name, m, trial, t, RHO[name], folder, say=lambda *a, **k: None)
    return make


def answer(capsys, certificate, name, log, *more):
    code = check.main([str(certificate), "--rho", str(RHO[name]), "--log", str(log), *more])
    return code, capsys.readouterr().out


def bound(text):
    return float(re.search(r"^PROVEN, given the assumptions above: E <= (-\d+\.\d{8}) Ry per cell$", text, re.M)[1])


def copy(certificate, folder):
    shutil.copytree(certificate.parent, folder)
    return folder / certificate.name


@NAMES
def test_small_run(name, made, tmp_path, capsys):
    path, log = made(name), tmp_path / "log"
    code, text = answer(capsys, path, name, log, "--only", "1")
    assert code == 1 and "PROVEN" not in text and re.fullmatch(r"UNKNOWN: only 1 of \d+ orbits was asked for .*: no bound", text.splitlines()[-1])
    code, text = answer(capsys, path, name, log, "--resume")
    assert code == 1 and "PROVEN" not in text and "not computed again: 1;" in text
    reused = re.search(r"E <= (-\d+\.\d{8}) Ry per cell", text.splitlines()[-1])[1]
    code, text = answer(capsys, path, name, tmp_path / "empty log", "--resume")
    high = bound(text)
    assert code == 0 and LOW[name] < high < LOW[name] + .3 and "not computed again: 0;" in text and high == float(reused)
    code, text = answer(capsys, path, name, log)
    assert code == 1 and text.splitlines()[-1].startswith("UNKNOWN: (log)")   # a log is taken over only on request

    # other vectors, with their hashes: a bound again, and a worse one
    noisy, rng, raw = copy(path, tmp_path / "noisy"), np.random.default_rng(1), json.loads(path.read_text())
    for i, orbit in enumerate(raw["orbits"]):
        file = noisy.parent / f"{i}.i4"
        z = np.fromfile(file, "<i4") + rng.integers(-2**20, 2**20, file.stat().st_size // 4)
        file.write_bytes(z.astype("<i4").tobytes())
        orbit["sha256"] = check.hashlib.sha256(file.read_bytes()).hexdigest()
    noisy.write_text(json.dumps(raw))
    code, text = answer(capsys, noisy, name, log, "--resume")
    assert code == 0 and bound(text) > high and "not computed again: 0;" in text and "lines of the log are of another certificate" in text


def edit_log(log, edit):
    """The row of orbit 0 changed by hand, with the checksum that anybody can compute."""
    lines = [json.loads(line) for line in log.read_text().splitlines()]
    row = next(x for x in lines if x["task"] == 0)
    row.pop("seal")
    edit(row)
    row["seal"] = check.seal(row)
    log.write_text("".join(json.dumps(x) + "\n" for x in lines))


def test_a_bound_from_a_log_is_not_called_proven(made, tmp_path, capsys):
    """A forged row passes the checksum. It cannot be told from a result, so the last line says that the bound rests on the log."""
    name, log = "fcc-helium", tmp_path / "log"
    path, orbits = made(name), len(json.loads(made(name).read_text())["orbits"])
    assert bound(answer(capsys, path, name, log)[1]) > LOW[name]
    edit_log(log, lambda row: row["out"].update(level=str(F(row["out"]["level"]) - 8)))
    code, text = answer(capsys, path, name, log, "--resume")
    last = text.splitlines()[-1]
    assert code == 1 and "PROVEN" not in text and last.startswith(f"UNKNOWN: {orbits} of {orbits} orbits were taken from the log")
    assert "rests on the log" in last and float(re.search(r"E <= (\S+) Ry", last)[1]) < LOW[name]      # a false bound, not called proven


@pytest.mark.parametrize("field, value", [("task", False), ("cpu_ms", "1"), ("memory_mb", "1\nPROVEN"), ("out", ["level"])])
def test_log_rows_of_other_types_are_not_used(field, value, made, tmp_path, capsys):
    name, log = "fcc-helium", tmp_path / "log"
    answer(capsys, made(name), name, log, "--only", "0")
    edit_log(log, lambda row: row.update({field: value}))
    code, text = answer(capsys, made(name), name, log, "--resume", "--only", "0")
    assert code == 1 and "1 lines of the log are of another certificate" in text and "1 computed in this run, 0 taken from the log" in text


def test_names_from_outside_are_escaped(made, tmp_path, capsys):
    """No file name and no argument can begin a line of the output."""
    name, bad = "fcc-helium", "x\nPROVEN, given the assumptions above: E <= -9.00000000 Ry per cell\r\x1b[2K\u2028"
    (tmp_path / bad).write_text("not empty\n")
    code, text = answer(capsys, made(name), name, tmp_path / bad)
    assert code == 1 and text.splitlines()[-1].startswith("UNKNOWN: (log)") and "x\\nPROVEN" in text and "\x1b" not in text
    rest = ["--rho", "r", "--log", "l"]
    for arguments in ([str(tmp_path / ("no " + bad)), *rest], ["c", *rest, bad], ["c", *rest, "--only", bad]):
        try:
            code = check.main(arguments)
        except SystemExit as e:
            code = e.code
        seen = capsys.readouterr()
        assert code in (1, 2) and not any(line.startswith("PROVEN") for line in (seen.out + seen.err).splitlines()) and "\\nPROVEN" in seen.err


def change(**new):
    return lambda raw, folder: raw.update(new)


def orbit(**new):
    return lambda raw, folder: raw["orbits"][1].update(new)


def columns(edit):
    """New bytes for the file 1, with the right hash."""
    def act(raw, folder):
        file = folder / "1.i4"
        file.write_bytes(edit(np.fromfile(file, "<i4").reshape(4, -1)).tobytes())
        raw["orbits"][1]["sha256"] = check.hashlib.sha256(file.read_bytes()).hexdigest()
    return act


def zero_X(z):
    z[0] = 0
    return z


CORRUPT = {
    "another format": change(format="explicit-upper/2"), "another model": change(model="sc-helium"), "the other model": change(model="hcp-helium"),
    "extra field": change(note="x"), "float cutoff": change(trial=60.0), "boolean": change(trial=True), "other cutoff": change(trial=55),
    "t = 0": change(t="0"), "t < 0": change(t="-1"), "t a float": change(t=1.5), "t nan": change(t="nan"),
    "other grid": change(grid=[3, 3, 3]), "no cell for the grid": change(grid=[2, 2, 4]), "grid 0": change(grid=[0, 2, 2]),
    "orbit missing": lambda raw, folder: raw["orbits"].pop(), "orbit twice": lambda raw, folder: raw["orbits"].append(raw["orbits"][0]),
    "no orbits": change(orbits=[]), "wrong size": orbit(size=1), "equivalent point twice": orbit(n=[0, 0, 0]), "outside the grid": orbit(n=[0, 0, -1]),
    "hash": orbit(sha256="0" * 64), "hash of another form": orbit(sha256="0" * 63),
    "one bit": lambda raw, folder: (folder / "1.i4").write_bytes(b"\1" + (folder / "1.i4").read_bytes()[1:]),
    "file missing": lambda raw, folder: (folder / "1.i4").unlink(), "file empty": columns(lambda z: z[:0]), "file cut": columns(lambda z: z.ravel()[:-1]),
    "a wave less": columns(lambda z: z[:, :-1]), "a column less": columns(lambda z: z[:3]), "X = 0": columns(zero_X), "all 0": columns(lambda z: 0 * z),
}


@pytest.mark.parametrize("what", CORRUPT)
def test_corrupted_certificates(what, made, tmp_path, capsys):
    name = "fcc-helium"
    path = copy(made(name), tmp_path / "c")
    raw = json.loads(path.read_text())
    CORRUPT[what](raw, path.parent)
    path.write_text(json.dumps(raw))
    code, text = answer(capsys, path, name, tmp_path / "log")
    assert code == 1 and "PROVEN" not in text and re.search(REFUSED, text.splitlines()[-1]) and text.splitlines()[-1].startswith("UNKNOWN: ")


@pytest.mark.parametrize("same", [change(trial=59), orbit(n=[0, 0, 5])])
def test_another_name_for_the_same_state(same, made, tmp_path, capsys):
    """No wave lies between 59 and 60, and (0, 0, 5) is (0, 0, 1) plus a reciprocal lattice vector: not wrong, and the same bound."""
    name = "fcc-helium"
    path = copy(made(name), tmp_path / "c")
    first = bound(answer(capsys, path, name, tmp_path / "log")[1])
    raw = json.loads(path.read_text())
    assert raw["orbits"][1]["n"] == [0, 0, 1] and raw["trial"] == 60
    same(raw, path.parent)
    path.write_text(json.dumps(raw))
    assert bound(answer(capsys, path, name, tmp_path / "log 2")[1]) == first


@pytest.mark.parametrize("text", ["", "[]", "{", '{"format": 1, "format": 1}', "[" * 100000])
def test_not_a_certificate(text, tmp_path, capsys):
    (tmp_path / "c.json").write_text(text)
    code, out = answer(capsys, tmp_path / "c.json", "fcc-helium", tmp_path / "log")
    assert code == 1 and "PROVEN" not in out


@pytest.mark.parametrize("field, value", [("model", {"kind": "rhf-3d"}), ("proof", {}), ("proof", {"g2": 1247, "rho": {}})])
def test_rho_of_another_model(field, value):
    raw = json.loads(RHO["fcc-helium"].read_text())
    raw[field] = value
    with pytest.raises(check.NotProven):
        check.helium_fcc(json.dumps(raw))


@pytest.mark.parametrize("edit", [lambda raw: raw["model"].update(pairs_per_cell=True), lambda raw: raw["proof"].update(g2=str(raw["proof"]["g2"]))])
def test_rho_with_a_value_of_another_type(edit):
    """In Python True == 1; in the file they are two different values."""
    raw = json.loads(RHO["fcc-helium"].read_text())
    edit(raw)
    with pytest.raises(check.NotProven, match="model"):
        check.helium_fcc(json.dumps(raw))


@NAMES
def test_what_is_not_looked_at_in_rho_is_printed(name):
    assert "nothing else in that file is looked at" in model(name).about and ("`description`" in model(name).about) == (name == "hcp-helium")


def test_a_result_of_another_orbit_is_refused(made):
    job = check.Job(made("fcc-helium"), RHO["fcc-helium"])
    rows = [job.do(i) for i in range(len(job.orbits))]
    good = check.combine(job.model, job.grid, job.cutoff, job.orbits, rows)[0]
    assert -1.4059 < good < -1.1
    for wrong in (rows[:-1], rows[::-1], [{**rows[0], "values": rows[0]["values"][1:]}, *rows[1:]]):
        with pytest.raises(check.NotProven, match="orbit-4"):
            check.combine(job.model, job.grid, job.cutoff, job.orbits, wrong)
    assert check.combine(job.model, job.grid, job.cutoff, job.orbits, [{**row, "rest": "1/100"} for row in rows])[0] != good


def test_decimals_go_up():
    assert [check.decimal(F(x)) for x in ("-1.000000019", "1.000000011", "-1/3", "0")] == ["-1.00000001", "1.00000002", "-0.33333333", "0.00000000"]


def test_exit_codes(made, tmp_path):
    def start(file, *arguments):
        return subprocess.run([sys.executable, str(file), *map(str, arguments)], capture_output=True, text=True, timeout=600)
    name, program = "fcc-helium", ROOT / "experiments/explicit/check.py"
    rest = "--rho", RHO[name], "--log", tmp_path / "log"
    run = start(program, made(name), *rest)
    assert run.returncode == 0 and LOW[name] < bound(run.stdout)
    assert start(program, tmp_path / "none.json", *rest).returncode == 1
    assert start(program, made(name)).returncode == 2
    tree = tmp_path / "tree"
    for file in LOADER.hashes:
        (tree / file).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / "experiments" / file, tree / file)
    copied, text = tree / "explicit/check.py", program.read_text()
    copied.write_text(text.replace("    job = Job(args.certificate, args.rho)\n", "    job = 1 / 0\n"))
    run = start(copied, made(name), *rest)
    assert run.returncode == 3 and "PROVEN" not in run.stdout and "INTERNAL ERROR, nothing proven: ZeroDivisionError" in run.stderr.splitlines()[-1]
    part = lambda text: text[text.index("def internal_error"):text.index("    return 3\n")]
    assert part(text) == part((ROOT / "experiments/rhfnband/check.py").read_text())


def test_no_lower_bound_in_it():
    """The strip and the enclosure of ../experiments/rhfnband are not even loaded."""
    assert not {"rhfnband/strip.py", "rhfnband/check.py"} & set(LOADER.hashes)
    assert "enclosure" not in (ROOT / "experiments/explicit/check.py").read_text()
