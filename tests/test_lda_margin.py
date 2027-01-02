"""experiments/lda_certificate/margin.py and level.py on a small frame (waves up to 10/bohr, 8 columns).

This frame is too crude for condition (1) with a level that is cheap to prove: |QJP| is 1.57 Ry against 0.40 of the frame in the repository. So the level
step runs here alone, on a mesh of three cells and with a low level, and the rest runs with a level that is GIVEN (a stub). The whole proof with nothing
given is the run behind margin-he-fcc-exchange.json."""

import dataclasses
import functools
import json
import shutil
from fractions import Fraction as Fr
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
    import cuberoot
    import cuberoot_input
    import frame_make as fm
    import gap_cells
    import level
    import margin

Q2, GRID, GIVEN = 370, 96, "1.5"
CX = 1.5 * (3 / np.pi) ** (1 / 3)                                             # c in Ry
RECORD = HERE / "lda_certificate" / "margin-he-fcc-exchange.json"


@pytest.fixture(scope="module", autouse=True)
def programs():
    with PROGRAMS, ctx.workprec(128):
        yield


@pytest.fixture(scope="module")
def path(tmp_path_factory):
    folder = tmp_path_factory.mktemp("margin")
    with pytest.MonkeyPatch.context() as m:
        m.setattr(fm, "CACHE", folder)
        m.setattr(fm, "save", functools.partial(fm.save, cutoff=392**0.5))    # below the last wave of rho~, above those of p
        fm.produce(10.0, 2, 8, (3, 3, 3), folder / "small.xz")
    return folder / "small.xz"


@pytest.fixture(scope="module")
def rho(path):
    return margin.density_of(*check.load(path))


def given_level(m):
    m.setattr(level, "prove", lambda cr, pot, lev, **more: {"given": str(lev)})


@pytest.fixture(scope="module")
def out(path, rho):
    with pytest.MonkeyPatch.context() as m:
        given_level(m)
        m.setattr(margin, "density_of", lambda data, sha: rho)
        return margin.prove(path, GIVEN, q2=Q2, grid=GRID, steps=16)


@pytest.fixture(scope="module")
def potentials(out):
    rho, gp, a, _, _, _, bound = out["parts"]
    return [margin.potential(core.FCC, bound, rho, gp, a, x) for x in (margin.LOCAL_H, margin.LOCAL_J)]


def by_hand(rho, gp, a, g, factor):
    """V + V_H[rho~] - factor c p at the waves g in floats, with the crystal written out; the mean is that of p alone."""
    kappa, omega = 4 * np.pi**2 / 7.4**2, 7.4**3 / 4
    metric = np.array([[3, -1, -1], [-1, 3, -1], [-1, -1, 3]])
    k2 = kappa * np.einsum("ij,jk,ik->i", g, metric, g)
    k2[k2 == 0] = np.inf
    there = {tuple(x): float(y * rho.unit) for x, y in zip(rho.g.tolist(), rho.n, strict=True)}
    root = {tuple(x): float(y) * 2.0**-cuberoot.P_BITS for x, y in zip(gp.tolist(), a, strict=True)}
    r, p = (np.array([t.get(tuple(x), 0.0) for x in g.tolist()]) for t in (there, root))
    q = np.where(np.isinf(k2), 0, k2) * 0.2**2
    local = 2 / omega * np.exp(-q / 2) * (-4 * np.pi * 2 / k2 + (2 * np.pi)**1.5 * 0.2**3 * (-9.1120234 + 1.69836797 * (3 - q)))
    return np.where(np.isinf(k2), 0, local) + 8 * np.pi * r / k2 - factor * CX * p


def test_potentials_and_beta(out, potentials):
    """The coefficients, the mean and the minimum against floats; without the 8/9 the bound moves by (8/9) c max p and is false."""
    rho, gp, a, *_ = out["parts"]
    for (pot, mean), factor in zip(potentials, (4 / 3, 20 / 9), strict=True):
        w = by_hand(rho, gp, a, np.r_[np.zeros((1, 3), dtype=np.int64), pot.g], factor)
        assert np.abs(w[1:] - np.ldexp(pot.v.astype(float), -core.V_BITS)).max() < 1e-12
        assert abs(w[0] - float(mean)) < 1e-12
        box = np.zeros((96,) * 3)
        np.add.at(box, tuple((pot.g % 96).T), w[1:])
        low = np.fft.fftn(box).real.min()
    assert low - 0.9 < float(out["low"]) <= low                              # the loss between the points of this grid is about 0.8
    beta = float(out["nu"]) - w[0] - low
    assert beta <= float(out["beta"]) < beta + 1
    wrong = float(margin.least(potentials[0][0], GRID) + potentials[0][1])
    assert wrong > low + w[0] + 0.5
    box[:] = 0
    np.add.at(box, tuple((gp % 96).T), np.array([float(x) for x in a]) * 2.0**-cuberoot.P_BITS)
    assert wrong - float(out["low"] + out["mean_j"]) == pytest.approx(8 / 9 * CX * np.fft.fftn(box).real.max(), abs=0.1)


def test_frame_bounds_against_ffts(out, potentials):
    """PHP, PJP and |QJP| at random points from FFTs: below the bounds, and near them at the points where they are largest."""
    _, _, _, g, u, frames, _ = out["parts"]
    u = np.ldexp(u.astype(float), -core.U_BITS)
    n, kappa = 96, 4 * np.pi**2 / 7.4**2
    metric = np.array([[3, -1, -1], [-1, 3, -1], [-1, -1, 3]])
    rng, at = np.random.default_rng(5), tuple((g % n).T)
    for (pot, _), bound in zip(potentials, (out["of_h"], out["of_j"]), strict=True):
        box = np.zeros((n,) * 3)
        box[tuple((pot.g % n).T)] = np.ldexp(pot.v.astype(float), -core.V_BITS)
        real, tops, outs = np.fft.fftn(box).real, [], []
        for wedge, frame in zip(core.FCC.wedges, frames, strict=True):
            for t in [*rng.uniform(-1, 1, (6, 3)), *np.array(np.meshgrid(*[[-1, 1]] * 3)).reshape(3, 8).T]:
                k = np.array([float(x) for x in core.wedge_point(core.FCC, wedge, [core.ball(Fr(float(x))) for x in t])])
                psi = np.polynomial.chebyshev.chebval3d(*t, frame[:, :, :, 0]) @ u
                wave = np.zeros((n,) * 3)
                wave[at] = psi
                image = np.fft.ifftn(np.fft.fftn(wave) * real).real
                image[at] += kappa * np.einsum("ij,jk,ik->i", g + k, metric, g + k) * psi
                s, m = psi @ psi, psi @ image[at]
                assert abs(s - 1) <= float(bound.eps)
                tops.append(m / s)
                outs.append(np.sqrt((image**2).sum() / s - (m / s)**2))
        assert max(tops) <= float(bound.top) < max(tops) + 5e-3
        assert max(outs) <= float(bound.out) < max(outs) + 3e-2


def test_the_parts_add_up(out):
    """The numbers of the program from its parts, and the sum that does not depend on nu."""
    x = {k: float(out[k]) for k in ("nu", "kappa", "kappa_P", "level", "lemma1", "mean_h", "mean_j", "e")}
    assert x["lemma1"] == pytest.approx(float(out["of_j"].out)**2 / (x["level"] - float(out["of_j"].top)))
    assert x["kappa"] == pytest.approx(x["level"] - x["lemma1"] + x["mean_j"] - x["nu"] - x["e"])
    assert x["kappa_P"] == pytest.approx(x["nu"] - x["mean_h"] - float(out["of_h"].top) - x["e"])
    lo, hi = out["nu"] + out["kappa"], out["nu"] - out["kappa_P"]
    assert out["nu"] <= lo - Fr(4, 5) * (lo - hi) and out["kappa_P"] > 0
    for nu, word in ((str(lo), "kappa ="), (str(lo + Fr(1, 100)), "kappa ="), (str(hi - Fr(1, 10**9)), "kappa_P ="), ("nan", "nu is not"), (0.25, "as text")):
        with pytest.raises(core.Bad, match=word):
            margin.divide(lo, hi, nu, Fr(1, 2))
    assert margin.divide(lo, hi, str(hi), Fr(1, 2))[2] == 0


def test_level(potentials):
    """Three cells, a low level. A level above the float value is not proved, and a skipped cell is refused."""
    pot, small = potentials[1][0], {"mesh": 1, "inner": 8.0, "outer": 40.0}
    done = level.prove(core.FCC, pot, Fr(-1, 20), **small)
    assert done["cells"] == 3 and done["smallest_margin"] > 0
    with pytest.raises(core.Bad, match="level 2"):
        level.prove(core.FCC, pot, Fr(4, 5), **small)
    cells = gap_cells.mesh(1)
    name = next(iter(cells))
    for less in ({**cells, name: cells[name][1:]}, {k: v for k, v in cells.items() if k != name}):
        with pytest.raises(core.Bad):
            level.prove(core.FCC, pot, Fr(-1, 20), cells=less, **small)
    with pytest.raises(core.Bad):
        level.prove(core.FCC, pot, -0.05, **small)


def test_faults_in_the_inputs(out, path, rho, tmp_path, monkeypatch):
    density, gp, a, g, _, _, bound = out["parts"]
    with pytest.raises(core.Bad, match="rho~ > 0"):                          # p times 1.01 (even integers, as the program wants them)
        margin.step_to_rho(density, gp, np.array([2 * round(int(x) * 1.01 / 2) for x in a]), Fr(1, 1000), GRID)
    keep = np.arange(len(gp)) != 7
    with pytest.raises(core.Bad, match="p: the waves"):                      # one wave missing
        margin.potential(core.FCC, bound, density, gp[keep], np.array(a)[keep], margin.LOCAL_J)
    with pytest.raises(core.Bad, match="the frame: the waves"):
        margin.need_list(core.FCC, np.delete(g, 5, axis=0), [0] * (len(g) - 1), "the frame")
    b = np.array(a)
    b[3] += 2
    with pytest.raises(core.Bad, match="symmetry"):
        margin.potential(core.FCC, bound, density, gp, b, margin.LOCAL_J)
    data = check.load(path)[0]
    data["c0"] = data["c0"] * (1 + 2**-30)
    check.save(tmp_path / "other.xz", data)
    monkeypatch.setattr(margin, "density_of", lambda data, sha: rho)
    with pytest.raises(core.Bad, match="not made from this frame"):
        margin.prove(tmp_path / "other.xz", GIVEN)
    for level_text, share, word in ((0.9, "1/2", "as text"), ("x", "1/2", "not a number"), (GIVEN, "1", "the share")):
        with pytest.raises(core.Bad, match=word):
            margin.prove(path, level_text, share=share)


def test_the_file_is_read_once(out, path, rho, tmp_path, monkeypatch):
    """Another valid frame takes the place of the file after the first read. The result is that of the first contents, with their digest."""
    data, sha = check.load(path)
    data["c0"] = data["c0"] * (1 + 2**-30)
    check.save(tmp_path / "other.xz", data)
    file, load, reads = tmp_path / "frame.xz", check.load, []
    shutil.copy(path, file)

    def load_and_replace(name):
        reads.append(name)
        got = load(name)
        shutil.copy(tmp_path / "other.xz", file)
        return got
    given_level(monkeypatch)
    monkeypatch.setattr(check, "load", load_and_replace)
    new = margin.prove(file, GIVEN, q2=Q2, grid=GRID, steps=16)
    assert reads == [file] and load(file)[1] != sha
    assert new["sha"] == sha and new["rho_sha"] == rho[1]
    assert all(new[x] == out[x] for x in ("nu", "kappa", "kappa_P", "beta"))


def test_the_source_line_of_a_density(path, rho, tmp_path, monkeypatch):
    """Without `given`, cuberoot_input.frame reads the certificate of ../gaproute and names it; the numbers do not depend on the way in."""
    data, sha = check.load(path)
    names = []
    monkeypatch.setattr(check, "load", lambda name: names.append(name) or (data, sha))
    cuberoot_input.frame(tmp_path / "a.json")
    assert [x.parts[-3:] for x in names] == [("gaproute", "certificates", "fcc.xz")]
    a = json.loads((tmp_path / "a.json").read_text())
    start = f"density of U(1-F)U* of experiments/gaproute/certificates/fcc.xz (sha256 {sha}), made without exchange; its frame defect is at most "
    assert a["source"].startswith(start) and a["source"][len(start):] == rho[0].source.split("at most ")[1]
    b = cuberoot.load(tmp_path / "a.json")[0]
    assert (b.n, b.unit, b.sup) == (rho[0].n, rho[0].unit, rho[0].sup)
    with pytest.raises(core.Bad, match="does not name the digest"):
        cuberoot_input.frame(tmp_path / "b.json", given=(data, sha, "density of another frame"))


def test_no_record_without_a_proof(path, rho, monkeypatch):
    """With the factor 4/3 in J the numbers are false."""
    given_level(monkeypatch)
    monkeypatch.setattr(margin, "density_of", lambda data, sha: rho)
    wrong = margin.prove(path, GIVEN, q2=Q2, grid=GRID, steps=16, local=Fr(4, 3))
    assert wrong["proved"] is False
    for flag in (False, None, 1, "true"):
        with pytest.raises(core.Bad, match="proves nothing"):
            margin.record({**wrong, "proved": flag}, "none")
    del wrong["proved"]
    with pytest.raises(core.Bad, match="proves nothing"):
        margin.record(wrong, "none")


def test_b_is_not_an_input(potentials):
    """The level does not change with a wrong sum |v_G| in the potential."""
    pot, small = potentials[1][0], {"mesh": 1, "inner": 8.0, "outer": 40.0}
    right = level.prove(core.FCC, pot, Fr(-1, 20), **small)
    for b in (0, pot.b * (1 - core.half_power(70)), 10 * pot.b):
        assert level.prove(core.FCC, dataclasses.replace(pot, b=core.arb(b)), Fr(-1, 20), **small) == right


def test_nu_is_exact(out):
    """Seven digits of nu are kept, and a nu without a short decimal is marked as rounded."""
    lo, hi = out["nu"] + out["kappa"], out["nu"] - out["kappa_P"]
    for nu, text in ((f"{float(lo + hi) / 2:.6f}1", None), (str(Fr(round((lo + hi) / 2 * 3000) * 3 + 1, 9000)), "rounded down")):
        exact, kappa, kappa_p = margin.divide(lo, hi, nu, Fr(1, 2))
        p = margin.record({**out, "nu": exact, "kappa": kappa, "kappa_P": kappa_p}, "none")["proved_Ry"]
        assert Fr(p["nu"]) == Fr(nu) and (p["nu_decimal"] == nu if text is None else text in p["nu_decimal"])


def test_the_command(out, tmp_path, monkeypatch, capsys):
    """Floats that fail cost only the comparison, and the stored maxima are those of the proof. There is no way to bring a density."""
    monkeypatch.setattr(margin, "prove", lambda *_, **__: out)
    for fail in (np.linalg.LinAlgError("no convergence"), {"kappa": float("nan")}):
        def floats(_, fail=fail):
            assert json.loads((tmp_path / "r.json").read_text())["proved"] is True            # it is written before
            if isinstance(fail, dict):
                return fail
            raise fail
        monkeypatch.setattr(margin, "floats", floats)
        monkeypatch.setattr("sys.argv", ["margin.py", "x", "-o", str(tmp_path / "r.json")])
        assert margin.main() == 0
        r = json.loads((tmp_path / "r.json").read_text())
        assert r["proved"] is True and "comparison failed" in r["float_Ry"] and "comparison failed" in capsys.readouterr().out
        assert r["proved_Ry"]["nu"] == str(out["nu"]) and "peak_GiB" in r
    assert Fr(r["parts_Ry"]["eps_upper"]) >= out["eps"] == max(check.ends(out[x].eps)[1] for x in ("of_h", "of_j"))
    monkeypatch.setattr("sys.argv", ["margin.py", "x", "--density", "y"])
    with pytest.raises(SystemExit):
        margin.main()


def test_record():
    """The stored run: its numbers fit together, each proved number is on the safe side of its float value, and nothing in it is conditional."""
    r = json.loads(RECORD.read_text())
    p, f, x = r["proved_Ry"], r["float_Ry"], r["parts_Ry"]
    assert r["proved"] is True and r["conditional_on"] == [] and r["frame_sha256"] == check.load(HERE / "lda_certificate" / "fcc-exchange.xz")[1]
    kappa, kappa_p, beta, nu = (float(p[k]) for k in ("kappa_lower", "kappa_P_lower", "beta_upper", "nu_decimal"))
    assert Fr(p["nu"]) == Fr(p["nu_decimal"])
    assert 0 < kappa < f["kappa"] and 0 <= kappa_p < f["kappa_P"] and f["beta"] < beta < f["beta"] + 0.5
    assert 0.7 < float(p["margin_lower"]) < f["margin"] < float(p["margin_lower"]) + 0.2
    got = float(Fr(x["level_L"])) - float(x["loss_of_Lemma_1_upper"]) + float(x["mean_J_lower"]) - float(x["operator_error_upper"]) - nu
    assert got == pytest.approx(kappa, abs=1e-5)
    assert got + kappa_p == pytest.approx(float(p["margin_lower"]), abs=1e-5)
    study = json.loads((HERE / "lda_certificate" / "results.json").read_text())
    assert "0.886" in json.dumps(study) and abs(f["margin"] - 0.886) < 0.01
