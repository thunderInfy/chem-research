"""The files for a second checker of the crystal energies (experiments/second_checker). SPEC.md is handed to somebody who has not seen our
programs, so these tests ask two things. Do the conventions written there, as programmed in float_from_spec.py from the text alone, give the
numbers that our programs read and build? And does the text keep our results and the names of our programs to itself?"""
import hashlib
import io
import json
import lzma
import re
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from flint import ctx
from plain_imports import PlainImports

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "experiments" / "second_checker"
CASES = {name: HERE / "cases" / f"{name}.xz" for name in ("argon-a", "argon-b", "diamond-a", "diamond-b")}
SPEC, EXPECTED = (HERE / "SPEC.md").read_text(), (HERE / "expected.md").read_text()
FLOATS = PlainImports(HERE)
ARGON = PlainImports(ROOT / "experiments" / "gaproute_bands")
DIAMOND = PlainImports(*[ROOT / "experiments" / x for x in ("diamond_energy", "diamond_gap", "gaproute_bands", "gaproute")])
with FLOATS:
    import float_from_spec as fs
with ARGON:
    import make_argon
with DIAMOND:
    import direct  # noqa: F401  # isort: skip    (first: it puts the folders in the right order)
    sys.path.insert(0, str(ROOT / "experiments" / "diamond_energy"))
    import make_trial  # isort: skip
K = np.array([0.31, -0.17, 0.72])                                   # a point without symmetry, units of 2 pi / a


@pytest.fixture(scope="module", params=CASES)
def case(request):
    return request.param, fs.Trial(CASES[request.param])


def ours(name):
    """What our checker reads: waves, columns, potential, frames, and the projector operator at K on these waves."""
    if name.startswith("argon"):
        with ARGON, ctx.workprec(make_argon.energy.PREC):
            t = make_argon.energy.read(make_argon.helium.load(CASES[name])[0])
            pot = make_argon.energy.potential(make_argon.AR, make_argon.energy.ARGON, t.nq, t.stars)
            reciprocal = np.array(make_argon.taylor.RECIPROCAL)
            p, h = make_argon.projectors(make_argon.UNIT * (t.g @ reciprocal + K))
            unit = make_argon.core.V_BITS
    else:
        with DIAMOND, ctx.workprec(make_trial.energy.PREC):
            t = make_trial.energy.read(make_trial.dm.check.load(CASES[name])[0])
            pot = make_trial.energy.potential(t.density)
            reciprocal = np.array(make_trial.columns.RECIPROCAL)
            p = make_trial.projectors(make_trial.UNIT * (t.g @ reciprocal), make_trial.UNIT * K)
            h = make_trial.H * np.eye(2)
            unit = make_trial.core.V_BITS
    return t.g @ reciprocal, t.u, t.frames, pot.g @ reciprocal, np.ldexp(pot.v.astype(float), -unit), p @ h @ p.T


def test_the_spec_reads_a_file_as_our_programs_do(case):
    name, t = case
    waves, u, frames, m, v, nonlocal_part = ours(name)
    assert np.array_equal(waves, t.waves)
    assert np.array_equal(np.ldexp(u.T.astype(float), -34), t.u)
    assert all(np.array_equal(a, b) for a, b in zip(frames, t.c, strict=True))
    assert len(m) == len(t.op.m) - 1
    mine = t.op.block(m.astype(int), np.zeros((1, 3), int))[:, 0]
    assert abs(mine - v).max() < 1e-13 and abs(v).max() > 0.1
    p = t.cr.columns(t.cr.u * (t.waves + K), t.waves)
    assert abs(p @ t.cr.h @ p.T - nonlocal_part).max() < 1e-12 * abs(nonlocal_part).max()


def eps(m):
    """The sign rule of SPEC.md 3.4."""
    minus = [i for i in range(3) if m[i] < 0]
    d = minus if len(minus) % 2 == 0 else [i for i in range(3) if i not in minus]
    return (-1)**(sum(abs(m[i]) for i in d) // 2)


def test_our_rounded_potential_is_one_number_for_each_star(case):
    """SPEC.md 2.1: the rounding is made once for each star and carried over it with the signs, so v is exactly symmetric."""
    name, _ = case
    _, _, _, m, v, _ = ours(name)
    table = {tuple(map(int, x)): y for x, y in zip(m, v, strict=True)}
    for x, y in table.items():
        rep = tuple(sorted(map(abs, x), reverse=True))
        assert y == table[rep] * (1 if name.startswith("argon") else eps(x))
        assert y == table[tuple(-i for i in x)]


def test_the_files_have_the_container_and_ranges_of_the_spec(case):
    name, _ = case
    with np.load(io.BytesIO(lzma.decompress(CASES[name].read_bytes())), allow_pickle=False) as z:
        f = {k: z[k] for k in z.files}
        assert all(i.compress_type == 0 for i in z.zip.infolist()) and len(z.files) == len(z.zip.infolist())
    diamond = name.startswith("diamond")
    assert set(f) == {"crystal", "nk", "nq", "columns", "s", "shift", "u", "c0", "c1", "c2"} | ({"stars"} if diamond else set())
    assert f["crystal"].shape == () and f["crystal"].dtype == ("<U7" if diamond else "<U2") and f["crystal"].nbytes == (28 if diamond else 8)
    assert 1 <= f["nk"] < 100000 and 3 <= f["nq"] < 8000 and 1 <= f["columns"] < 1000
    for c in (f["c0"], f["c1"], f["c2"]):
        assert c.dtype == "<f8" and np.isfinite(c).all() and all(1 <= x <= 64 for x in c.shape[:3]) and c.shape[3:] == (4, f["columns"])


def test_the_trial_orbitals_are_nearly_orthonormal_and_give_upper_bounds(case):
    """A wrong Chebyshev convention or a wrong order of the corners would give neither."""
    _, t = case
    for wedge, x in ((0, (0.3, 0.6, 0.2)), (1, (0.9, 0.1, 0.5)), (2, (0.7, 0.8, 0.9))):
        levels, s = t.ritz(wedge, x)
        exact = np.linalg.eigvalsh(t.op.h(fs.corner(wedge, x), t.waves))[:4]
        assert abs(s - 1).max() < 0.2
        assert (levels > exact - 1e-12).all() and abs(levels - exact).max() < 0.5


@pytest.mark.parametrize("name, beta", [("argon-b", 1.0), ("diamond-b", 2.45)])
def test_the_gap_claim_is_false_where_expected_md_says_so(name, beta):
    """In floats: a finite basis gives an upper bound of lambda_5, and at X it is far below beta'."""
    assert f"| {name}.xz | {beta} |" in SPEC
    t, m = fs.Trial(CASES[name]), fs.sphere(60)
    assert np.linalg.eigvalsh(t.op.h(fs.CORNER["X"], m))[4] < beta - 0.1


def test_the_files_are_those_of_expected_md():
    for path in CASES.values():
        assert hashlib.sha256(path.read_bytes()).hexdigest() in EXPECTED
    assert "must never be handed to the clean room" in " ".join(EXPECTED.split("\n\n")[1].split())


def test_the_spec_keeps_our_results_and_programs_to_itself():
    assert not re.search(r"\w\.py\b|experiments/|notes/|tests/|PROOFS|expected\.md", SPEC)
    assert not re.search("chebyshev grid|gauss|block size|margin|cpu", SPEC, re.I)
    results = [x for x in re.findall(r"-?\d+\.\d{8,}", EXPECTED) if x.lstrip("-")[:6] in SPEC]
    assert not results, results


RECORDS = sorted(x.stem for x in (HERE / "results").glob("*.json"))


@pytest.mark.parametrize("name", RECORDS)
def test_the_float_program_agrees_with_the_proved_records(name):
    """Eight Gauss points in each direction; expected.md says how far they are converged."""
    assert "diamond-a" in RECORDS
    record = json.loads((HERE / "results" / f"{name}.json").read_text())
    assert record["verdict"].startswith("PROVED:")
    assert f"| {name}.xz | {float(Fraction(record['beta_prime']))} |" in SPEC
    mine, proved = fs.Trial(CASES[name]).integrals(8, float(Fraction(record["nu"]))), record.get("numbers", record)
    assert float(Fraction(record["lower"])) < mine["energy"] < float(Fraction(record["upper"]))
    for key, theirs, rel in (("B0", "B0", 1e-9), ("q", "q", 1e-9), ("distance", "a", 1e-9), ("R", "R", 1e-3)):
        middle, radius = ball(proved[theirs])
        assert abs(mine[key] - middle) <= radius + rel * abs(middle), key
    assert mine["eps"] <= sum(ball(proved["eps"]))


def ball(text):
    """Midpoint and radius of a printed ball."""
    return [float(x) for x in re.fullmatch(r"\[(\S+) \+/- (\S+)\]", text).groups()]
