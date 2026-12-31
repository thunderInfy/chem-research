"""The chord bound of notes/h2-well-depth.md and the list of distances built on it (experiments/h2_depth)."""
from fractions import Fraction as F
from pathlib import Path

import pytest
from plain_imports import PlainImports

DIR = Path(__file__).resolve().parents[1] / "experiments" / "h2_depth"
PLAIN = PlainImports(DIR)
# Sims and Hagstrom, J. Chem. Phys. 124, 094101 (2006), cut to 8 decimals: variational energies without a proven error
REFERENCE = {F(k, 10): F(e) for k, e in {8: "-1.02005667", 9: "-1.08364324", 10: "-1.12453972", 12: "-1.16493524", 13: "-1.17234715",
             14: "-1.17447571", 16: "-1.16858337", 18: "-1.15506873", 20: "-1.13813295", 30: "-1.05732627", 40: "-1.01639025",
             60: "-1.00083570"}.items()}


@pytest.fixture
def chords():
    with PLAIN:
        import chords
        yield chords


def test_chord_by_hand(chords):
    # f(1) = -1, f(2) = -4: the line 2 - 3R, so 2x^2 - 3x, smallest at x = 3/4 with -9/8
    assert chords.line((1, -1), (2, -1)) == (2, -3)
    assert chords.minimum((1, -1), (2, -1)) == F(-9, 8)
    # f(2) = -5: x^2 - 3x is smallest at x = 3/2, outside [1/2, 1]; f(2) = -1: -x^2 has no minimum inside
    assert chords.minimum((1, -2), (2, F(-5, 4))) == -2
    assert chords.minimum((1, -1), (2, F(-1, 4))) == -1
    for p, q in [((2, -1), (1, -1)), ((1, -1), (1, -1)), ((0, -1), (1, -1))]:
        with pytest.raises(ValueError):
            chords.minimum(p, q)


def test_reference_energies_lie_above_their_chords(chords):
    """Would fail if the scaling were wrong, for example with R E instead of R^2 E or with 1/R left out of the energy."""
    points = sorted(REFERENCE.items())
    for p, (r, e), q in zip(points, points[1:], points[2:]):
        a, b = chords.line(p, q)
        assert a / r**2 + b / r < e


def test_the_list_of_distances(chords):
    import plan
    left, middle, right = plan.candidates()
    for r, bound, _ in left + middle + right:
        assert r not in REFERENCE or bound < REFERENCE[r]
    found = plan.plans(left, middle, right)
    for n, width in (14, plan.WIDTHS[0]), (16, plan.WIDTHS[1]):
        bound, points = found[n]
        assert len(points) == n + 2 and points[0][0] < F("0.578") and points[-1][0] >= 33          # the ends of P8
        assert chords.lowest([p[:2] for p in points])[0] == bound >= plan.UPPER - width
        assert found[n - 1][0] < plan.UPPER - width
