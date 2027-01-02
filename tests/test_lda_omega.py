"""omega of the full helium frame from the two stored records, computed again in floats and in Ry throughout. A factor 2 planted in a unit is found."""
import json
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
    import energy
    import residual_bound as rb

FOLDER = HERE / "lda_certificate"
RESIDUAL, MARGIN, OMEGA = (FOLDER / f"{x}-he-fcc-exchange{y}.json" for x, y in (("residual", "-q30"), ("margin", ""), ("omega", "")))


@pytest.fixture(scope="module", autouse=True)
def programs():
    with PROGRAMS, ctx.workprec(energy.PREC):
        yield


def by_hand():
    """(omega, first term, second term) in Ry. No Hartree and no function of the program: a = 7.4 bohr, and (6) minimised over s on a fine grid."""
    part, proved = json.loads(RESIDUAL.read_text())["for_omega"], json.loads(MARGIN.read_text())["proved_Ry"]
    kappa, beta = float(proved["kappa_lower"]), float(proved["beta_upper"])
    low, square = (np.array([float(Fr(x[i])) for x in part["bins"]]) for i in (0, 1))
    s = np.linspace(0, kappa / (kappa + beta), 2001)[:-1, None]
    weight = (1 - s) * kappa + s * ((2 * np.pi / 7.4)**2 * low - beta)           # D in Ry: T is |G+k|^2
    first = np.sqrt((kappa * square / weight).sum(1).min() / (1 - float(Fr(part["eps"]))))
    second = sum(float(Fr(x)) for x in part["other_Ry"].values())
    return first + second, first, second


def agrees(out):
    """The bound is above the best omega over s, by less than the 64 values of s cost."""
    return 1 - 1e-9 < float(Fr(out["omega_exact"])) / by_hand()[0] < 1 + 1e-3


def compute():
    return rb.omega_of_files(RESIDUAL, MARGIN, None, None)


def test_omega_from_the_two_records():
    out, (omega, first, second) = compute(), by_hand()
    assert agrees(out)
    assert float(out["terms_Ry"]["first term"]) == pytest.approx(first, rel=1e-3)
    assert float(out["terms_Ry"]["second term"]) == pytest.approx(second, rel=1e-4)
    assert omega**2 <= float(out["omega2_Ry2_at_most"]) < omega**2 * 1.002
    stored = json.loads(OMEGA.read_text())
    assert stored == out                                                    # with the hashes of both records and of the program
    frame = check.load(FOLDER / "fcc-exchange.xz")[1]
    assert frame == stored["frame_sha256"] == json.loads(RESIDUAL.read_text())["frame_sha256"] == json.loads(MARGIN.read_text())["frame_sha256"]
    # the flags, in Hartree and converted by hand, give the same number
    flags = rb.omega_of_files(RESIDUAL, None, (Fr("0.593815") / 2, Fr("31.6226") / 2), None)
    assert flags["omega_exact"] == out["omega_exact"]


@pytest.mark.parametrize("factor", [Fr(1), Fr(1, 4)])
def test_a_factor_2_in_the_unit_of_the_margin(monkeypatch, factor):
    """The record read as if it were in Hartree, or halved twice."""
    monkeypatch.setattr(rb, "hartree", lambda x: x * factor)
    assert not agrees(compute())


@pytest.mark.parametrize("name", ["kappa_lower", "beta_upper"])
@pytest.mark.parametrize("factor", [Fr(2), Fr(1, 2)])
def test_a_factor_2_in_one_number(monkeypatch, name, factor):
    real = rb.from_margin

    def wrong(margin, sha):
        proved = margin["proved_Ry"]
        return real(margin | {"proved_Ry": proved | {name: str(Fr(proved[name]) * factor)}}, sha)
    monkeypatch.setattr(rb, "from_margin", wrong)
    assert not agrees(compute())


@pytest.mark.parametrize("factor", [2, Fr(1, 2)])
def test_a_factor_2_in_the_second_term(monkeypatch, factor):
    real = rb.omega_record
    monkeypatch.setattr(rb, "omega_record", lambda part, *more: real(
        part | {"other_Ry": {k: str(Fr(x) * factor) for k, x in part["other_Ry"].items()}}, *more))
    assert not agrees(compute())


def test_margin_records_that_are_refused():
    margin = json.loads(MARGIN.read_text())
    sha, proved = margin["frame_sha256"], margin["proved_Ry"]
    assert rb.from_margin(margin, sha) == (Fr("0.2969075"), Fr("0.0742265"), Fr("15.8113"))
    for change, text in (({"units": "Ha, bohr"}, "units"), ({"frame_sha256": "0" * 64}, "different frames"), ({"conditional_on": ["a density"]}, "is conditional on"),
                         ({"proved": False}, "does not say"), ({"proved": 1}, "does not say"), ({"proved": "true"}, "does not say"),
                         ({"proved_Ry": {}}, "no margin record"), ({"proved_Ry": proved | {"kappa_lower": 0.5}}, "not text"),
                         ({"proved_Ry": proved | {"kappa_lower": "0"}}, "needs kappa"), ({"proved_Ry": proved | {"kappa_P_lower": "-0.01"}}, "needs kappa")):
        with pytest.raises(core.Bad, match=text):
            rb.from_margin(margin | change, sha)
    with pytest.raises(core.Bad, match="different frames"):
        rb.from_margin(margin, None)
    with pytest.raises(core.Bad, match="'proved'"):                          # a record of the older program
        rb.from_margin({k: v for k, v in margin.items() if k != "proved"}, sha)


def test_omega_refuses_a_margin_record_without_the_flag(tmp_path):
    """The same through the files: nothing but the flag is missing."""
    margin = json.loads(MARGIN.read_text())
    del margin["proved"]
    (tmp_path / "m.json").write_text(json.dumps(margin))
    with pytest.raises(core.Bad, match="'proved'"):
        rb.omega_of_files(RESIDUAL, tmp_path / "m.json", None, None)


def test_residual_records_that_are_refused(tmp_path):
    data = json.loads(RESIDUAL.read_text())
    part = data["for_omega"]
    assert rb.from_residual(data) == part
    assert "parts_read_from_state" not in data
    other = part["other_Ry"]
    fewer = dict(list(other.items())[1:])
    for change, text in (({"program": "another"}, "program or units"), ({"units": "Ha"}, "program or units"), ({"frame_sha256": None}, "its frame"),
                         ({"parts_read_from_state": ["wedge0"]}, "from an earlier one"), ({"for_omega": None}, "not the numbers"),
                         ({"for_omega": part | {"other_Ry": fewer}}, "a part is missing"), ({"for_omega": part | {"eps": 0.0}}, "not text"),
                         ({"for_omega": part | {"other_Ry": dict.fromkeys(other, "-1")}}, "negative"),
                         ({"for_omega": part | {"bins": [["1"]]}}, "not the numbers"), ({"for_omega": part | {"bins": [["1", "-1"]]}}, "negative")):
        with pytest.raises(core.Bad, match=text):
            rb.from_residual(data | change)
    (tmp_path / "r.json").write_text(json.dumps(data | {"parts_read_from_state": ["wedge0"]}))
    with pytest.raises(core.Bad, match="from an earlier one"):
        rb.omega_of_files(tmp_path / "r.json", MARGIN, None, None)
    with pytest.raises(core.Bad, match="no record of a run"):
        rb.from_residual({"verdict": "NOT PROVED: a test"})


def test_no_parts_from_a_file(monkeypatch, tmp_path, capsys):
    """`prove` has no option for a directory of intermediate results."""
    monkeypatch.setattr("sys.argv", ["residual_bound.py", "prove", str(FOLDER / "fcc-exchange.xz"), str(RESIDUAL), "--record", str(tmp_path / "o.json"),
                                     "--state", str(tmp_path)])
    with pytest.raises(SystemExit) as e:
        rb.main()
    assert e.value.code == 2 and "--state" in capsys.readouterr().err


def test_command_line(monkeypatch, tmp_path, capsys):
    def run(*more):
        monkeypatch.setattr("sys.argv", ["residual_bound.py", "omega", str(RESIDUAL), *map(str, more)])
        return rb.main()
    assert run("--margin", MARGIN, "--record", tmp_path / "o.json") == 0
    assert json.loads((tmp_path / "o.json").read_text()) == json.loads(capsys.readouterr().out) == compute()
    for wrong in ((), ("--margin", MARGIN, "--kappa-ha", 1, "--beta-ha", 1), ("--kappa-ha", 1), ("--margin", tmp_path / "none"), ("--margin", MARGIN, "--record", MARGIN)):
        with pytest.raises(SystemExit) as e:
            run(*wrong)
        assert e.value.code == 2
