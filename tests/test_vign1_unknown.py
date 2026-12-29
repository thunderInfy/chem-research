"""A failed search of experiments/vign1 says UNKNOWN and why, writes nothing and ends with the exit code of the checkers. B4 to B8
are the inputs of the known limits in notes/validated-ignition.md, with A and D2 of made_up.py for O and O2, at 1100 K."""
import sys
from functools import partial
from pathlib import Path

import numpy as np
import pytest
from flint import ctx
from made_up import mechanism_text, sources, thermo_text

HERE = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
NAMES = ("check", "check_frame", "search", "reactor", "growth", "scaling", "frames", "enclose", "collocation", "closing", "certify")

# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import certify
    import check_frame
    import collocation
    import scaling
    import search
    ours = {name: sys.modules[name] for name in NAMES}
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

from chemcert.check import Rejected  # noqa: E402

B4 = "2A(+M)=>D2(+M) 1 0 0\nLOW/1E180 0 0/"
B6 = "2A(+M)=>D2(+M) 1E-310 0 0\nLOW/1E-310 0 0/"
B5 = "2A(+M)=>D2(+M) 1E-150 0 0\nLOW/1E20 0 0/\nA/1E-170/"  # D2 counts as 1 in M, and the ball of its amount contains 0
B5_BOTH = B5 + " D2/1E-170/"
B7 = "2A(+M)=>D2(+M) 1E-150 0 0\nLOW/1E-170 0 0/"
B8 = "2A+M=>D2+M 1 0 880000\nA/1E100/"  # E/T = 800 as for 640000 K at 800 K
B8_SHORT = "2A+M=>D2+M 1 0 820000\nA/1E100/"  # exp(-E/T) is 0 in floats up to 1100.5 K only
OVERFLOW = "2A=>D2 1E300 0 -200000"  # exp(ln A + 200000 K / T) = exp(872) at 1100 K


@pytest.fixture
def toy(tmp_path, monkeypatch, capsys):
    """toy(reaction): the case "toy", pure A at 1100 K. toy.run(program, ...): its exit code, what it printed, the output file."""
    ctx.prec = 53
    for name, module in ours.items():  # for inspect.getsource and for the process pools
        monkeypatch.setitem(sys.modules, name, module)
    for name in ("collocation", "frames"):
        monkeypatch.setattr(ours[name], "OUT", tmp_path / "out")
    files, out = (tmp_path / "mechanism", tmp_path / "thermo"), tmp_path / "certificate.json"

    def make(reaction):
        files[0].write_text(mechanism_text(reaction))
        files[1].write_text(thermo_text(D2=("H   2", -20000, 0)))
        monkeypatch.setitem(scaling.CASES, "toy", (files, 1100, 101325, {"A": "1"}, ["A", "D2"]))
        monkeypatch.setattr(search, "H2_FILES", files)
        monkeypatch.setattr(search, "hydrogen", lambda read, *_: search.problem_of(read, 1100, 101325, {"A": "1"}, ["A", "D2"]))
        return files

    def run(program, *more):
        arguments = {"certify": ["toy", str(out)], "search": [str(out)], "collocation": ["toy"]}[program]
        monkeypatch.setattr(sys, "argv", [program, *arguments, *more])
        code = ours[program].main()
        return code, capsys.readouterr().out, out
    make.run = run
    return make


def is_unknown(code, printed, reason):
    last = printed.splitlines()[-1]
    return code == 1 and printed.count("UNKNOWN") == 1 and last.startswith("UNKNOWN: no certificate found, ") and reason in last


@pytest.mark.parametrize("program, reaction, reason", [
    ("certify", B6, "a denominator too close to zero for a float"),  # 1/(kinf + k0 [M]) overflows
    ("certify", OVERFLOW, "OverflowError"),
    ("collocation", OVERFLOW, "OverflowError"),
    ("search", OVERFLOW, "no step length in floats at T = 1100.00 K: it is 0"),  # f is a ball there and does not overflow
    ("search", B6, "no step length in floats at T = 1100.00 K: the last Taylor terms are all 0"),
    ("certify", B5, "array must not contain infs or NaNs"),  # J in the solver of SciPy
    ("certify", B5_BOTH, "array must not contain infs or NaNs"),
    ("collocation", B5, "array must not contain infs or NaNs"),
    ("collocation", B5_BOTH, "array must not contain infs or NaNs"),
    ("search", B5, "a denominator that is not proven nonzero"),
    ("search", B5_BOTH, "no step length in floats at T = 1100.00 K: the last Taylor terms are all 0"),
    ("search", B7, "no step length in floats at T = 1100.00 K: the last Taylor terms are all 0"),
    ("search", B8, "no step length in floats at T = 1100.00 K: the last Taylor terms are all 0"),
])
def test_failed_search(toy, program, reaction, reason):
    toy(reaction)
    code, printed, out = toy.run(program)
    assert is_unknown(code, printed, reason) and not out.exists()
    out.write_text("an older certificate")
    code, printed, out = toy.run(program)
    assert is_unknown(code, printed, reason) and out.read_text() == "an older certificate"


def test_states_at_once(toy):
    """B6 at many states at once: numpy gives NaN, and only a warning, where the same state alone raises."""
    toy(B6)
    floats = scaling.case_reactor("toy").at(float)
    with pytest.raises(ArithmeticError, match=r"f and J in floats at 3 states at once, T = 1100\.00 to 1200\.00 K: overflow"):
        collocation.batch(floats.f, [[1100.0], [1150.0], [1200.0]])


def test_result_that_is_not_finite():
    """Without an exception on the way: the first bad value is named, with its T."""
    def with_values(value, slope):
        return lambda x, jacobian: ([x[0], value], [[1.0, 0.0], [0.0, slope]])
    points = [[1100.0, 1.0], [1150.0, 1.0]]
    with pytest.raises(ArithmeticError, match=r"f\[1\] = nan at T = 1100\.00 K"):
        collocation.batch(with_values(np.nan, 1.0), points)
    with pytest.raises(ArithmeticError, match=r"J\[1, 1\] = inf at T = 1100\.00 K"):
        collocation.batch(with_values(1.0, np.inf), points)
    f, jacobian = collocation.batch(lambda x, jacobian: ([(x[0] * -1.0).exp()], [[x[0] * 1e-320 * 1e-10]]), [[1100.0], [1200.0]])
    assert (f == 0).all() and (jacobian == 0).all()  # underflow is allowed


def test_last_cause(toy):
    """The solver halves the step after a failed evaluation; when it gives up it says what failed."""
    toy(B6)
    reactor = scaling.case_reactor("toy")
    model, floats = collocation.Model(reactor), reactor.at(float)
    with pytest.raises(Rejected, match=r"toy: the step became too short at t = 0.*last cause.*floats.*T = 1100\.00.*overflow"):
        collocation.solve(model.at.f, lambda y: collocation.batch(floats.f, y), model.start, lambda t: np.full((1, len(t)), 1100.0),
                          np.array([400.0]), np.array([400.0]), "toy", 8, 1e-14, end=1.0)


def either_end(files, code, printed, out):
    """UNKNOWN with a reason and no file, or a certificate on which the checker decides; not a traceback and not silence."""
    if not out.exists():
        assert is_unknown(code, printed, "")
        return
    assert code == 0 and "UNKNOWN" not in printed
    try:
        a, b, _ = check_frame.check(search.json.loads(out.read_text()), *sources(files))
    except Rejected as reason:
        assert str(reason)
    else:
        assert 0 < a < b


def test_wrong_jacobian(toy):
    """B4: an entry of J is finite and wrong in floats."""
    files = toy(B4)
    either_end(files, *toy.run("certify"))


@pytest.mark.parametrize("reaction", [B7, B8_SHORT], ids=["B7", "B8"])
def test_lost_rate(toy, monkeypatch, reaction):
    """f is 0 in floats and not in balls: the solver needs only the balls, certify also divides by f in floats. Coarser than the
    program (degree 20, tolerance 1e-26), which takes minutes for B8."""
    files = toy(reaction)
    setting = collocation.Setting("toy")
    assert setting.floats.f([float(v) for v in setting.model.start])[0] == 0 < setting.model.at.f(setting.model.start)[0]
    code, printed, _ = toy.run("collocation", "--degree", "8", "--tolerance", "1e-08")
    assert code == 0 and printed.splitlines()[-1].startswith("delay (not proven) ") or is_unknown(code, printed, "")
    monkeypatch.setattr(certify, "prepare", partial(certify.prepare, degree=8, tolerance=1e-8))  # it takes up the path from above
    either_end(files, *toy.run("certify"))


@pytest.mark.parametrize("program, inside", [("certify", "prepare"), ("search", "search"), ("collocation", "Setting")])
def test_programming_error_keeps_its_traceback(toy, monkeypatch, program, inside):
    def raising(error):
        def function(*_, **__):
            raise error
        monkeypatch.setattr(ours[program], inside, function)
    toy(OVERFLOW)
    for error in (Rejected("a reason\non two lines"), ArithmeticError("a reason"), ValueError("a reason"), np.linalg.LinAlgError("a reason")):
        raising(error)
        code, printed, out = toy.run(program)
        assert is_unknown(code, printed, "a reason") and not out.exists()
    raising(TypeError("a mistake in the program"))
    with pytest.raises(TypeError, match="a mistake in the program"):
        toy.run(program)
