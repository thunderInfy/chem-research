"""The certificate that the wedges of the gap route and their images fill the zone (experiments/gaproute/wedges.py): on the wedges that the
programs use, with errors made on purpose, and against two tests that share no code with it: every separating form is evaluated again, with
images and translates computed here, and for random k the images that contain k are counted."""
import random
import subprocess
import sys
from dataclasses import replace
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

import numpy as np
import pytest
from plain_imports import PlainImports

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"
with PlainImports(EXPERIMENTS / "gaproute"):
    import core
    import wedges
with PlainImports(EXPERIMENTS / "gaproute_bands"):
    import energy

CRYSTALS = {"fcc": core.FCC, "hcp": core.HCP, "ar": energy.AR}
GROUP = {name: [t.tolist() for t in core.group(cr)] for name, cr in CRYSTALS.items()}
ONE = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
MIRROR = [[-1, 0, 0], [0, 1, 0], [0, 0, 1]]              # reduced coordinates; in neither group
BOTH = pytest.mark.parametrize("name", ["fcc", "hcp"])


def certify(name, bodies=None, group=None, metric=None):
    cr = CRYSTALS[name]
    return wedges.certify(bodies or cr.wedges, group or GROUP[name], metric or cr.metric, cr.top)


def refused(condition, *args, **kwargs):
    with pytest.raises(wedges.Refused) as why:
        certify(*args, **kwargs)
    assert why.value.condition == condition, why.value
    return why.value


def moved(wedge, shift):
    return tuple(tuple(x + Fr(s) for x, s in zip(p, shift)) for p in wedge)


def image(wedge, t):
    return tuple(tuple(sum(p[i] * t[i][q] for i in range(3)) for q in range(3)) for p in wedge)


def corners(wedge, top):
    return list(wedge) + ([] if top is None else [tuple(x + y for x, y in zip(p, top)) for p in wedge])


def sheared(name):
    """The first wedge with its last corner moved parallel to the face of the others: another body with the same volume."""
    first, *rest = CRYSTALS[name].wedges
    last = tuple(x + y / 3 for x, y in zip(first[-1], first[1]))
    return [(*first[:-1], last), *rest]


def count(name, bodies, group, points=150, seed=1):
    """For random k = m/P the number of (T, wedge, n) with k in wedge T + n, in integers. P is a prime, so few k are on a face; those are
    left out. Returns the array of the numbers."""
    top, prime, rng = CRYSTALS[name].top, 1000003, random.Random(seed)
    scale = int(np.lcm.reduce([Fr(x).denominator for w in bodies for p in corners(w, top) for x in p]))
    k = np.array([[rng.randrange(prime) for _ in range(3)] for _ in range(points)], dtype=np.int64) * scale
    lattice = np.array(list(product(range(-3, 4), repeat=3)), dtype=np.int64) * scale * prime
    places = k[:, None, :] - lattice[None, :, :]
    total, on_face = np.zeros(points, dtype=int), np.zeros(points, dtype=bool)
    for wedge, t in product(bodies, group):
        corner = np.array([[int(x * scale) for x in p] for p in corners(wedge, top)]) @ np.array(t)
        assert abs(corner).max() <= 2 * scale                        # so the translates with |n_q| <= 3 are enough for 0 <= k < 1
        a, b, c = corner[1] - corner[0], corner[2] - corner[0], corner[3] - corner[0]
        dual = np.array([np.cross(b, c), np.cross(c, a), np.cross(a, b)])
        volume = int(a @ dual[0])
        x = (places - corner[0] * prime) @ dual.T * np.sign(volume)  # the coordinates along a, b, c, times |volume| prime
        full = abs(volume) * prime
        if top is None:
            slack = np.stack([x[..., 0], x[..., 1], x[..., 2], full - x.sum(-1)])
        else:
            slack = np.stack([x[..., 0], x[..., 1], full - x[..., 0] - x[..., 1], x[..., 2], full - x[..., 2]])
        low = slack.min(0)
        total += (low > 0).sum(1)
        on_face |= (low == 0).any(1)
    assert on_face.sum() < points / 10
    return total[~on_face]


@pytest.mark.parametrize("name,order,shares", [("fcc", 48, ["3/8", "3/8", "1/4"]), ("hcp", 24, ["1"]), ("ar", 48, ["3/8", "3/8", "1/4"])])
def test_the_wedges_of_the_programs_fill_the_zone(name, order, shares):
    got = wedges.of_crystal(core, CRYSTALS[name])
    assert (got.order, got.images) == (order, order * len(shares)) and got.shares == tuple(map(Fr, shares))
    assert (count(name, CRYSTALS[name].wedges, GROUP[name]) == 1).all()


@BOTH
def test_every_form_separates_and_no_translate_is_missing(name):
    cr = CRYSTALS[name]
    assert all((24 * x).denominator == 1 for w in cr.wedges for k in corners(w, cr.top) for x in k)
    pairs = {(p.j, p.i, p.t, p.n): p for p in certify(name).pairs}
    used, scale = 0, 24                                  # every corner times 24 is an integer vector
    for (j, w), (i, v), t in product(enumerate(cr.wedges), enumerate(cr.wedges), GROUP[name]):
        mine, theirs = ([tuple(int(scale * x) for x in k) for k in body] for body in (corners(w, cr.top), image(corners(v, cr.top), t)))
        for n in product(range(-3, 4), repeat=3):
            key = j, i, tuple(map(tuple, t)), n
            other = [tuple(x + scale * s for x, s in zip(k, n)) for k in theirs]
            if key in pairs:
                p, used = pairs[key], used + 1
                assert any(p.form)
                assert max(sum(f * x for f, x in zip(p.form, k)) for k in mine) <= p.bound * scale
                assert min(sum(f * x for f, x in zip(p.form, k)) for k in other) >= p.bound * scale
            elif key != (j, j, ONE, (0, 0, 0)):
                assert any(max(a) <= min(b) or max(b) <= min(a) for a, b in zip(zip(*mine), zip(*other))), key
    assert used == len(pairs)


@BOTH
def test_the_same_wedges_written_in_another_way_pass(name):
    first, *rest = CRYSTALS[name].wedges
    shifted = [moved(first, (1, -2, 3)), *rest]
    assert certify(name, shifted).shares == certify(name).shares
    for t in GROUP[name]:
        if name == "fcc" or t[2][2] == 1:                # the prism is given by its triangle and top: T must keep top
            assert certify(name, [image(first, t), *rest]).shares == certify(name).shares


def test_half_a_cell_along_the_axis_is_another_right_choice_for_hcp():
    """The heights 1/2 to 1 are, modulo 1, the image of 0 to 1/2 under the reflection."""
    bodies = [moved(core.HCP.wedges[0], (0, 0, "1/2"))]
    certify("hcp", bodies)
    assert (count("hcp", bodies, GROUP["hcp"]) == 1).all()


PLANTED = {
    "another body of the same volume": sheared,
    "moved by a fraction": lambda name: [moved(CRYSTALS[name].wedges[0], ("1/5", 0, 0)), *CRYSTALS[name].wedges[1:]],
    "reflected by a matrix outside the group": lambda name: [image(CRYSTALS[name].wedges[0], MIRROR), *CRYSTALS[name].wedges[1:]],
}


@BOTH
@pytest.mark.parametrize("error", PLANTED)
def test_a_wedge_in_the_wrong_place_is_refused_although_the_volume_is_right(name, error):
    cr, bodies = CRYSTALS[name], PLANTED[error](name)
    assert MIRROR not in GROUP[name]
    assert sum(core.shares(replace(cr, wedges=[moved(w, [-x for x in w[0]]) for w in bodies]))) == 1          # the old test sees nothing
    why = refused("b", name, bodies)
    (j, one, zero), (i, t, n) = why.images
    assert one == ONE and zero == (0, 0, 0) and (i, t, n) != (j, ONE, (0, 0, 0))
    assert f"wedge {j}" in str(why) and f"wedge {i}" in str(why)
    assert set(count(name, bodies, GROUP[name])) != {1}                  # and the overlap is real


def test_a_copy_of_one_wedge_instead_of_another_is_refused():
    a, b, c = core.FCC.wedges                            # a and b have the same volume
    assert refused("b", "fcc", [a, a, c]).images == ((0, ONE, (0, 0, 0)), (1, ONE, (0, 0, 0)))


@BOTH
def test_a_wedge_twice_is_refused(name):
    refused("b", name, [*CRYSTALS[name].wedges, CRYSTALS[name].wedges[0]])


def test_a_wedge_left_out_is_refused():
    for i in range(3):
        refused("c", "fcc", [w for j, w in enumerate(core.FCC.wedges) if j != i])
    # hcp has one wedge: without it nothing is left, and with half of it the volume is missing
    o, a, b = core.HCP.wedges[0]
    with pytest.raises(wedges.Refused) as why:
        wedges.certify([], GROUP["hcp"], core.HCP.metric, core.HCP.top)
    assert why.value.condition == "input"
    refused("c", "hcp", [(o, a, tuple((x + y) / 2 for x, y in zip(a, b)))])


@BOTH
def test_wrong_matrices_are_refused(name):
    group = GROUP[name]
    assert "form a group" in str(refused("a", name, group=group[:-1]))
    assert "form a group" in str(refused("a", name, group=[t for t in group if t != [list(r) for r in ONE]]))
    assert "twice" in str(refused("a", name, group=[*group, group[5]]))
    assert "twice" in str(refused("a", name, group=[*group[:-1], group[0]]))
    assert "determinant" in str(refused("a", name, group=[*group[:-1], [[2, 0, 0], [0, 1, 0], [0, 0, 1]]]))
    assert "metric" in str(refused("a", name, group=[*group[:-1], [[1, 1, 0], [0, 1, 0], [0, 0, 1]]]))
    # a subgroup is a group: then the volume is missing
    refused("c", name, group=[t for t in group if round(np.linalg.det(np.array(t))) == 1])


@BOTH
def test_a_group_that_does_not_preserve_the_metric_is_refused(name):
    """S^-1 T S for an integer S of determinant 1: a group of integer matrices of the right order, for another lattice."""
    s, inverse = np.array([[1, 1, 0], [0, 1, 0], [0, 0, 1]]), np.array([[1, -1, 0], [0, 1, 0], [0, 0, 1]])
    other = [(inverse @ np.array(t) @ s).tolist() for t in GROUP[name]]
    assert "metric" in str(refused("a", name, group=other))
    # with the wedges and the metric moved too, all is right again
    if name == "fcc":
        metric = (inverse @ np.array(core.FCC.metric) @ inverse.T).tolist()
        certify(name, [image(w, s.tolist()) for w in core.FCC.wedges], other, metric)


def test_floats_and_flat_wedges_are_refused():
    a, b, c = core.FCC.wedges
    refused("input", "fcc", [tuple(tuple(map(float, p)) for p in a), b, c])
    refused("input", "fcc", [(*a[:3], a[2]), b, c])
    refused("input", "fcc", group=[[[float(x) for x in r] for r in t] for t in GROUP["fcc"]])


def test_a_first_corner_that_core_would_ignore_is_refused():
    """core.wedge_point takes the first corner to be 0. A wedge moved by a lattice vector is right, but it is not what core would use."""
    bad = replace(core.FCC, wedges=(moved(core.FCC.wedges[0], (1, 0, 0)), *core.FCC.wedges[1:]))
    with pytest.raises(wedges.Refused, match="first corner"):
        wedges.of_crystal(core, bad)


def test_the_cartesian_wedges_of_the_argon_programs_are_the_same():
    """gap_cells.py takes the wedges from gaproute_projectors/bounds.py, in units of 2 pi / a."""
    theirs = energy.taylor.bounds.WEDGES.values()
    assert {frozenset(core.from_cube(*p) for p in w) for w in theirs} == {frozenset(w) for w in core.FCC.wedges}
    assert energy.AR.wedges == core.FCC.wedges and energy.AR.metric == core.FCC.metric


def test_the_command():
    run = subprocess.run([sys.executable, str(EXPERIMENTS / "gaproute" / "wedges.py")], capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert run.stdout.count("The images fill the zone once.") == 2
