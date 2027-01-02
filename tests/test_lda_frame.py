"""experiments/lda_certificate/frame_make.py on a small frame: written, read by the reader of ../gaproute/check.py, measured twice."""

import dataclasses
from pathlib import Path

import numpy as np
import pytest
from flint import ctx
from plain_imports import PlainImports

HERE = Path(__file__).resolve().parents[1] / "experiments"
PROGRAMS = PlainImports(*[HERE / x for x in ("lda_certificate", "gaproute", "gaproute_bands")])
with PROGRAMS:
    import check
    import core
    import energy
    import frame_compare
    import frame_make as fm

RADIUS, MESH, COLUMNS, DEGREES, ORDERS = 7.0, 2, 12, (4, 4, 3), (10, 9, 7)      # these Gauss points are exact for |U*U - 1|^2


@pytest.fixture(scope="module", autouse=True)
def programs():
    with PROGRAMS, ctx.workprec(energy.PREC):
        yield


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    """The frame, and the same made with H without exchange."""
    folder, keep = tmp_path_factory.mktemp("frame"), (fm.CACHE, fm.SNAPSHOTS)
    fm.CACHE = folder
    try:
        for name, exchange in (("good", True), ("bare", False)):
            fm.produce(RADIUS, MESH, COLUMNS, DEGREES, folder / f"{name}.xz", exchange)
    finally:
        fm.CACHE = keep[0]
    return folder


@pytest.fixture(scope="module")
def measured(made):
    g, u, frames, _, _ = fm.load(made / "good.xz")
    return fm.Measure(g, u, frames, ORDERS)


def by_hand(z, points=6):
    """U*U - 1 and |R_G|^2 at a few points, from dense tables and Clenshaw sums instead of FFTs and matrices of Chebyshev values."""
    table = {tuple(x): w for x, w in zip(z.box.g.tolist(), z.w.tolist(), strict=True)}
    w = np.array([[table.get((a - c, b - d, e - f), 0.0) for c, d, f in z.g.tolist()] for a, b, e in z.box.g.tolist()])
    b = np.array([[float(x) for x in row] for row in fm.cuberoot.arb_mat(fm.METRIC.astype(int).tolist()).tolist()]) * fm.KAPPA
    for i in np.linspace(0, len(z.c) - 1, points).astype(int):
        wedge, t = divmod(i, len(z.t))
        t, k = z.t[t], z.points[i]
        c = np.polynomial.chebyshev.chebval3d(*t, z.frames[wedge][:, :, :, 0])
        psi = sum(x * row for x, row in zip(c, z.u, strict=True))
        r = w @ psi
        kin = np.array([(g + k) @ b @ (g + k) for g in z.g])
        r[: len(psi)] += kin * psi
        r[: len(psi)] -= (psi @ r[: len(psi)]) * psi
        yield i, psi @ psi - 1, float(r @ r)


def test_reader_and_second_path(measured):
    z = measured
    hu = z.rows(z.w)
    for i, defect, r2 in by_hand(z):
        one = fm.State.__new__(fm.State)
        one.__dict__.update(z.__dict__, points=z.points[i:i + 1], weights=np.ones(1))
        mine = one.squares(z.c[i:i + 1], hu)[0].sum()
        assert abs(defect - z.defect[i]) < 1e-13
        assert abs(r2 - mine) < 1e-10 * r2
    assert abs(z.rho[0] - 2 * (1 - z.weights @ z.defect**2)) < 1e-12          # the trace of U(1-F)U*


def test_energy_program_takes_the_frame(made, measured):
    """energy.py's own integrals, in balls, with exchange put into the potential: the same q and the same r^2."""
    z = measured
    cr, nq, stars, g, n, u, _, frames = check.read(check.load(made / "good.xz")[0])
    pot = core.potential(cr, nq, stars)
    assert np.array_equal(pot.g, z.box.g[1:])
    pot = dataclasses.replace(pot, v=np.rint(np.ldexp(z.w[1:], core.V_BITS)).astype(np.int64))
    op = energy.Operator(energy.SYSTEMS["fcc"], core.grams(cr, pot, g, n, u), None, core.arb(0), 0)
    q = r2 = 0.0
    for i, (wedge, share) in enumerate(zip(cr.wedges, core.shares(cr), strict=True)):
        store, frame = energy.Store(None, "test"), core.Frame(frames[i])
        coefficients = energy.frame_bounds(op, wedge, frame, store, f"wedge{i}", 1)[3]
        got = energy.integrals(op, wedge, frame, coefficients, store, f"wedge{i}")
        q, r2 = q + float(share) * float(got[1].mid()), r2 + float(share) * float(got[2].mid())
    # W is cut at 2 RADIUS here, so W u reaches 3 RADIUS: 0.7% of r^2 lies beyond the rows of z.box, and a wider box has them all
    wide = fm.State(fm.Box((3 * RADIUS + 0.5) ** 2, 48), z.g, z.u, ORDERS)
    squares = wide.squares(z.c, wide.rows(np.pad(z.w, (0, len(wide.box.g) - len(z.w)))))[0]
    near = z.residual[0]
    assert np.allclose(squares[: len(near)], near, rtol=1e-9, atol=1e-16)
    assert abs(q - z.weights @ z.defect**2) < 1e-6 * q and abs(q - z.mean_square_defect()) < 1e-6 * q
    assert abs(r2 - squares.sum()) < 1e-6 * r2


def test_beta_has_the_potential_of_j(measured):
    """J = T + V + V_H - (4/3) c p - nu - (8/9) c p (note, section 1), so beta = nu - min(V + V_H - (20/9) c p). The minimum is at the
    nucleus, where the value is the sum of the coefficients. Levels and w leave out the mean of -(4/3) c p."""
    z = measured
    squares, _, top = z.residual
    there = (z.box.v + z.box.h * z.rho - 20 / 9 * fm.CX * z.p).sum() + 4 / 3 * fm.CX * z.p[0]                  # Ry; v and h are 0 at G = 0
    best = z.weigh(squares, z.w, z.p, top, [0.5])
    assert abs(best["beta_Ha"] - (top / 2 + fm.MARGIN / 4 - there / 2)) < 1e-9


def test_planted_faults(made, measured):
    """A scaled column shows in eps, exchange left out of H in the residual."""
    z = measured
    good = z.report()
    assert good["eps"] < 4e-3
    u = z.u.copy()
    u[0] *= 1.01
    assert fm.Measure(z.g, u, z.frames, (4, 4, 3)).report()["eps"] > 1.5e-2
    g, u, frames, _, _ = fm.load(made / "bare.xz")
    bare = fm.Measure(g, u, frames, (4, 4, 3)).report()
    assert bare["r2 inside Ry2"] > 100 * good["r2 inside Ry2"] and bare["omega2 Ry2"] > 1.1 * good["omega2 Ry2"]
    assert bare["energy Ry"] > good["energy Ry"]


def test_against_dense_program():
    """Same crystal and potential, and at 20 Ry the same energy and levels as ../lda_modified_gap/study.py."""
    x = frame_compare.compare(20, 2)
    assert x["largest difference of V_G Ry"] < 1e-14
    assert abs(x["E study Ry"] - x["E here Ry"]) < 1e-7
    assert max(abs(a - b) for a, b in zip(x["level study Ry"], x["level here Ry"], strict=True)) < 1e-7
