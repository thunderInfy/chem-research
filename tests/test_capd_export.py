"""The C++ vector field that experiments/vign1/capd_export.py writes for CAPD: its text, evaluated here in ball arithmetic, against
reactor.py. CAPD is not needed."""
import re
import sys
from fractions import Fraction as F
from pathlib import Path

import pytest
from flint import arb, ctx
from made_up import sources, thermo_text

ROOT = Path(__file__).resolve().parents[1]
# as in test_vign1.py: other experiments have a check.py too
OURS = "check", "search", "reactor", "capd_export"
theirs = {name: sys.modules.pop(name) for name in OURS if name in sys.modules}
sys.path.insert(0, str(ROOT / "experiments" / "vign1"))
from capd_export import SIZES, TIME_UNIT, doubles, export  # noqa: E402
from check import ball, reactor_of  # noqa: E402
from search import H2_FILES, hydrogen  # noqa: E402
sys.path.remove(str(ROOT / "experiments" / "vign1"))
for name in OURS:
    del sys.modules[name]
sys.modules.update(theirs)

from chemcert.mechanism import read_mechanism  # noqa: E402
from chemcert.reader import thermo_of  # noqa: E402

needs_h2 = pytest.mark.skipif(not all(p.exists() for p in H2_FILES), reason="mechanism not downloaded")
FREE = "h", "o", "oh", "ho2", "h2o2"


def number(top, bottom):
    return sum((arb(v) for v in top), arb(0)) / sum((arb(v) for v in bottom), arb(0))


def compiled(header):
    """The function of the header over balls: x -> out. C++ and Python agree on these expressions once the types are gone."""
    names = dict(log=lambda v: arb(v).log(), exp=lambda v: arb(v).exp(), sqr=lambda v: v * v, number=number, I=arb)
    values = re.search(r"return \{\n(.*?)\n  \};", header, re.S)[1]
    values = re.sub(r"-?0x[0-9a-f.]+p[+-]\d+", lambda m: repr(float.fromhex(m[0])), values)
    values = values.replace("number<I>", "number").translate(str.maketrans("{}", "[]"))
    body = re.search(r"Node p\[\], int\) \{\n(.*?)\n\}\n", header, re.S)[1]
    lines = [line.strip().removeprefix("Node ").removesuffix(";") for line in body.splitlines()]
    assert all(re.search(r"[A-Za-z]", re.sub(r"\de[+-]\d", "", line.split("=")[1])) for line in lines)  # C++ has no Node from a double
    program = compile("\n".join(lines), "header", "exec")

    def f(x):
        space = dict(names, p=eval(f"[{values}]", dict(names)), x=x, out=[None] * len(x))
        exec(program, space)
        return space["out"]
    return f


def exported(files, **options):
    return compiled(export(read_mechanism(files[0].columns), thermo_of(files[1]), **options))


def agree(files, states, **options):
    """Both at 300 bits: the values overlap, and are known to 60 digits, so overlap means equality to that."""
    before, ctx.prec = ctx.prec, 300
    try:
        ours = reactor_of(hydrogen(files), *files).at(ball)
        theirs = exported(files, **options)
        sizes = [1.0, *(options.get("sizes") or dict.fromkeys(FREE, 1.0)).values()]
        for state in states:
            x = [arb(v) for v in state]
            for a, b, size in zip(ours.f(x), theirs([v / s for v, s in zip(x, sizes)]), sizes, strict=True):
                b = b * size / ball(TIME_UNIT)
                assert a.overlaps(b)
                assert all(v.rad() < arb("1e-60") * abs(v) + arb("1e-75") for v in (a, b))  # some are 0 at the start
    finally:
        ctx.prec = before


OFF = [[1000.5, 0.0, 0.0, 0.0, 0.0, 0.0], [1234.0, 1e-9, 3e-8, 2e-7, 5e-10, 1e-10], [1700.0, 4e-7, 1e-7, 1e-7, 1e-8, 1e-9],
       [1400.0, -1e-9, 1e-9, -2e-9, 1e-10, -1e-11]]
# Rounded states of our own Taylor solution, from the start to just after the target
PATH = [[1100, 0.0, 0.0, 0.0, 0.0, 0.0],
        [1100, 5.92124e-15, 5.57433e-16, 2.69049e-16, 5.57575e-15, 6.04759e-18],
        [1100, 7.99257e-13, 9.32048e-14, 4.19093e-14, 2.38661e-13, 9.93379e-16],
        [1100.03, 8.82659e-11, 1.02996e-11, 4.67079e-12, 2.25301e-11, 8.51524e-14],
        [1105.31, 1.15786e-08, 1.31974e-09, 7.74359e-10, 7.05689e-10, 8.93504e-12],
        [1216.24, 2.43564e-07, 3.14673e-08, 2.06285e-08, 7.72175e-10, 1.33592e-11],
        [1419.64, 6.72571e-07, 1.07946e-07, 8.17341e-08, 6.96566e-10, 5.33712e-11],
        [1500.03, 8.1247e-07, 1.42465e-07, 1.12428e-07, 6.2135e-10, 7.41402e-11]]

# Every rate form that the exporter knows, with made-up numbers
REACTIONS = """ELEMENTS
H O N
END
SPECIES
h2 o2 h2o h o oh ho2 h2o2 n2
END
REACTIONS
h+o2=o+oh 1.04E14 0.0 15286.0
o+h2=h+oh 3.818E12 0.0 7948.0
DUPLICATE
o+h2=h+oh 8.792E14 0.0 19170.0
DUPLICATE
h2+M=h+h+M 4.577E19 -1.40 104380.0
h2/2.5/ h2o/12.0/
oh+oh=o+h2o 3.3E4 2.42 -1927.0
REV/ 1.1E5 2.3 1700.5/
h+o2(+M)=ho2(+M) 4.65E12 0.44 0.0
LOW/ 1.737E19 -1.23 0.0/
TROE/ 0.67 1.0E-30 1.0E30 1.0E100/
h2/1.3/ h2o/10.0/
h2o2(+M)=oh+oh(+M) 2.0E12 0.90 48749.0
LOW/ 2.49E24 -2.30 48749.0/
TROE/ 0.43 300.0 900.5/
ho2+ho2=h2o2+o2 1.3E11 0.0 -1630.0
END
"""
MADE_UP = dict(o2=("O   2", 0, 0), h2o=("H   2O   1", -3e4, 1.0),
               h=("H   1", 2.5e4, -0.5), o=("O   1", 2.9e4, 2.0), oh=("H   1O   1", 3.4e3, 1.5), ho2=("H   1O   2", 1e2, 3.7),
               h2o2=("H   2O   2", -1.8e4, 2.9), n2=("N   2", -900.0, 3.0))


@pytest.fixture(scope="module")
def made_up(tmp_path_factory):
    directory = tmp_path_factory.mktemp("made_up")
    h2 = [2.9, 8.3e-4, -1.5e-7, 1.5e-11, -6e-16, -813.0, -1.02]
    (directory / "mechanism").write_text(REACTIONS)
    (directory / "thermo").write_text(thermo_text(**{**MADE_UP, "h2": ("H   2", h2, h2)}))
    return sources([directory / "mechanism", directory / "thermo"])


def test_doubles_are_exact():
    for n in (0, 1, -(2**53) - 1, 10**60 + 7, 3**100, -(10**30)):
        assert sum(F(v) for v in doubles(n)) == n


@pytest.mark.parametrize("options", [{}, {"sizes": SIZES}, {"drop_underflow": True}], ids=str)
def test_made_up_mechanism(made_up, options):
    agree(made_up, OFF, **options)


@needs_h2
@pytest.mark.parametrize("options", [{}, {"sizes": SIZES}, {"drop_underflow": True}], ids=str)
def test_hydrogen(options):
    agree(sources(H2_FILES), OFF + PATH, **options)


def test_the_vanishing_terms(made_up):
    """Left out: exp(-T/1e-30) and exp(-1e100/T). Kept: exp(-T/1e30), and both terms of the other reaction."""
    def terms(drop):
        header = export(read_mechanism(made_up[0].columns), thermo_of(made_up[1]), drop_underflow=drop)
        return [line.count("exp(") for line in re.findall(r"Node lc\d+ = (.*);", header)]
    assert terms(False) == [3, 2] and terms(True) == [1, 2]


def test_a_changed_coefficient_is_noticed(made_up):
    header = export(read_mechanism(made_up[0].columns), thermo_of(made_up[1]))
    wrong = header.replace("0.75 - ", "0.75 + ", 1)
    assert wrong != header
    good, bad = (compiled(h)([arb(v) for v in OFF[1]]) for h in (header, wrong))
    assert any(not a.overlaps(b) for a, b in zip(good, bad))
