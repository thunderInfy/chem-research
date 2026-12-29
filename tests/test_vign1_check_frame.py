"""The checker of check_frame.py: a stiff problem with a known solution, M against samples, damaged certificates, and hydrogen."""
import copy
import json
import math
import sys
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from flint import arb, ctx
from made_up import run_and_count, sources

HERE = Path(__file__).resolve().parents[1] / "experiments" / "vign1"
NAMES = ("check", "check_frame", "search", "reactor", "growth", "scaling", "frames", "enclose", "collocation", "closing", "certify")

# Other experiments also have a module `check`: import ours, then put back what was there.
saved = {name: sys.modules.pop(name, None) for name in NAMES}
sys.path.insert(0, str(HERE))
try:
    import certify
    import check_frame as cf
    import collocation
    import enclose
    from check import Model
    from search import H2_FILES
finally:
    sys.path.remove(str(HERE))
    for name in NAMES:
        sys.modules.pop(name, None)
        if saved[name] is not None:
            sys.modules[name] = saved[name]

FAST, BITS, TOLERANCE = 10**8, 40, 1e-20
DEPTH, RISE = 3, Fraction(1, 2)
Rejected = cf.Rejected


def rates(x):
    """Solution T = 2 - exp(-t), a = exp(-2 t) from (1, 1): T = 1 + rise at t = -ln(1 - rise). The other rate is -FAST."""
    t, a = x
    b = 2 - t
    return [b + b * b - a, (b * b - a) * FAST - 2 * a]


def jacobian(x):
    b = 2 - x[0]
    return [[-1 - 2 * b, -1 + 0 * b], [-2 * FAST * b, -FAST - 2 + 0 * b]]


def floats(points):
    j = jacobian(points.T)
    return np.array(rates(points.T)).T, np.moveaxis(np.array([[np.broadcast_to(v, len(points)) for v in row] for row in j]), -1, 0)


def model():
    out = Model.__new__(Model)
    out.at = SimpleNamespace(f=lambda x, more=False: (rates(x), jacobian(x)) if more else rates(x))
    out.start, out.t_low, out.t_high = [arb(1), arb(1)], arb(0.5), arb(1.9)
    return out


@pytest.fixture(scope="module")
def known():
    """A certificate for the time ln 2, with the frame that follows the slow curve a = b^2."""
    target = arb(1.5)
    path = collocation.solve(rates, floats, model().start, lambda t: np.array([2 - np.exp(-t), np.exp(-2 * t)]) * (1 + 1e-7),
                             np.ones(2), np.ones(2), "known", 14, TOLERANCE, first=1e-6, target=target)
    times = []
    for begin, k in zip(path.times(), range(len(path))):
        times += [begin + float(path.width(k)) * u / (4 << DEPTH) for u in range(4 << DEPTH)]
    b = np.exp(-np.array([*times, begin + float(path.width(k))]))
    one = np.ones(len(b))
    nodes = np.rint(np.moveaxis(np.array([[one, one / FAST], [-2 * b, one]]), -1, 0) * 2.0**BITS).astype(np.int64)
    ctx.prec = 160
    middle = certify.nearest(path.delay(target) * 2**certify.TICK)
    reach = 2**certify.TICK // 10**15
    pieces = [dict(length=p["length"], p=p["p"], cuts=[[DEPTH, 1]] * 2**DEPTH) for p in path.pieces]
    return dict(tick=certify.TICK, order=15, a=middle - reach, b=middle + reach, e=path.e, size=[1.0, 1.0], floor=[0.0, 1e-3],
                tube=1e-9, aim=100 * TOLERANCE, pieces=pieces, frames=dict(bits=BITS, data=cf.pack(nodes)))


def examine(certificate, rise=RISE, jobs=1):
    try:
        return cf.examine(model(), certificate, cf.ball(1 + rise), jobs)
    except (ArithmeticError, KeyError, TypeError, ValueError, IndexError) as error:  # as in `check`
        raise Rejected(str(error)) from error


def test_known_solution(known, monkeypatch):
    monkeypatch.setitem(sys.modules, "check_frame", cf)  # the processes look it up by name
    margins = examine(known)
    ctx.prec = 160
    exact = arb(2).log() * arb(2)**known["tick"]
    assert exact > known["a"] and exact < known["b"]
    assert 0 < margins["bound of |T - p_T| at b, K"][0] < 1e-15
    assert margins == examine(known, jobs=2)


@pytest.mark.parametrize("rise", [Fraction(1, 10), Fraction(1, 2)])
def test_the_bound_contains_a_known_error(known, rise):
    """p_T moved by c everywhere: the true error is c, up to the error of the path. The bound contains it and is not far above."""
    bad, c = copy.deepcopy(known), 2.0**-40
    for piece in bad["pieces"]:
        piece["p"][0][0] += 2**(bad["e"][0] - 40)
    delay = -math.log(1 - rise)
    bad["a"], bad["b"] = (int(delay * v * 2**bad["tick"]) for v in (1 - 1e-7, 1 + 1e-7))
    bound, _ = examine(bad, rise)["bound of |T - p_T| at b, K"]
    assert c * (1 - 1e-6) < bound < 30 * c


# --- Damage ---

def edit(change):
    def damaged(certificate):
        out = copy.deepcopy(certificate)
        change(out)
        return out
    return damaged


def frame(change):
    def damaged(c):
        count = cf.DEGREE * sum(len(p["cuts"]) for p in c["pieces"]) + 1
        c["frames"]["data"] = cf.pack(change(cf.unpack(c["frames"]["data"], count, 2).copy()))
    return edit(damaged)


def put(key, value):
    def change(c):
        c[key] = value(c)
    return edit(change)


def coefficient(c):
    c["pieces"][2]["p"][1][3] += 2**(c["e"][1] - 20)


def jump(c):
    c["pieces"][3]["p"][0][0] += 2**(c["e"][0] - 20)


def swap(c):
    c["pieces"][2], c["pieces"][3] = c["pieces"][3], c["pieces"][2]


def misaligned(c):
    c["pieces"][2]["cuts"][:2] = [[DEPTH, 1], [DEPTH - 1, 1]]


def nan_in_p(c):
    c["pieces"][1]["p"][0][1] = math.nan


def nan_in_cuts(c):
    c["pieces"][1]["cuts"][0] = [DEPTH, math.nan]


def singular(nodes):
    nodes[8:13] = 0
    return nodes


def turned(nodes):
    nodes[4 * 8] = nodes[4 * 8][::-1]  # at a joint
    return nodes


REJECTED = {
    "coefficient": edit(coefficient),
    "jump": edit(jump),
    "missing subinterval": edit(lambda c: c["pieces"][2]["cuts"].pop()),
    "doubled subinterval": edit(lambda c: c["pieces"][2]["cuts"].append([DEPTH, 1])),
    "misaligned subinterval": edit(misaligned),
    "swapped pieces": edit(swap),
    "missing piece": edit(lambda c: c["pieces"].pop(2)),
    "singular P": frame(singular),
    "another P at a joint": frame(turned),
    "too few matrices": frame(lambda m: m[:-4]),
    "too many matrices": frame(lambda m: np.r_[m, m[:4]]),
    "no matrices": edit(lambda c: c["frames"].update(data="AAAA")),
    "bits too large": edit(lambda c: c["frames"].update(bits=1000)),
    "bits NaN": edit(lambda c: c["frames"].update(bits=math.nan)),
    "tube too small": put("tube", lambda c: 1e-25),
    "tube too large": put("tube", lambda c: 10.0),
    "tube NaN": put("tube", lambda c: math.nan),
    "S zero": put("size", lambda c: [0.0, 1.0]),
    "S infinite": put("size", lambda c: [math.inf, 1.0]),
    "NaN in p": edit(nan_in_p),
    "NaN in the cuts": edit(nan_in_cuts),
    "a past the crossing": put("a", lambda c: c["b"]),
    "b before the crossing": put("b", lambda c: c["a"]),
    "b behind the path": put("b", lambda c: 2 * c["b"]),
    "a above b": put("a", lambda c: c["b"] + 1),
    "a not an integer": put("a", lambda c: float(c["a"])),
}


@pytest.mark.parametrize("name", REJECTED)
def test_damaged_certificates_are_rejected(known, name):
    with pytest.raises(Rejected) as error:
        examine(REJECTED[name](known))
    print(f"{name}: {error.value}")


def test_other_choices_are_accepted(known):
    """Other cuts, P, tube and S for the same path and interval: the claim stays true, and is still proved."""
    noise = np.random.default_rng(1).integers(-9, 9, (4 * sum(len(p["cuts"]) for p in known["pieces"]) + 1, 2, 2))
    finer = edit(lambda c: c["pieces"][2]["cuts"].__setitem__(0, [DEPTH, 2]))
    examine(frame(lambda m: m + noise)(finer(known)))
    examine(put("tube", lambda c: 2e-9)(put("size", lambda c: [2.0, 0.5])(known)))


def test_other_model(known):
    other = model()
    other.start = [arb(1), arb(1.001)]
    with pytest.raises(Rejected, match="leave the tube|before a|at b"):
        cf.examine(other, known, arb(1.5))
    other = model()
    other.t_high = arb(1.4)
    with pytest.raises(Rejected, match="NASA"):
        cf.examine(other, known, arb(1.5))


# --- The proposal of w ---

@pytest.fixture(scope="module")
def results(known):
    chain = cf.Chain(known, 2)
    return chain, [cf.local(model(), chain, k) for k in range(len(chain.where))]


def march(results, known, change, at):
    """The march with the matrix `change(length of the part)` instead of M on subinterval `at`."""
    chain, rows = results
    piece, _, count = chain.part(at, 0)
    rows = list(rows)
    rows[at] = [dict(rows[at][0], m=change(float(chain.time_width(piece)) / count))]
    return cf.march(chain, model().start, rows, arb(1.5), known["a"], known["b"])


def exchange(length):
    """Two variables that decay fast by the diagonal, 40 times per step, but together not at all: (1, 1) is constant."""
    rate = 40 * cf.STEPS / length
    return np.array([[-rate, rate], [rate, -rate]])


def test_a_step_is_halved_where_no_w_is_found(known, results, monkeypatch):
    """On the whole step, the update of the left ends one by one diverges. A valid w exists: any (v, v) with v' > g."""
    with pytest.raises(Rejected, match="no bound found"):
        cf.euler(exchange(cf.STEPS), np.array([1e-3, 1e-3]), np.array([1.0, 2.0]), 1.0)
    steps, euler, at = [], cf.euler, len(results[1]) // 2

    def recorded(a, d, left, h):
        out = euler(a, d, left, h)
        if a[0, 1] == -a[0, 0]:
            steps.append(Fraction(h))
        return out
    monkeypatch.setattr(cf, "euler", recorded)
    margins = march(results, known, exchange, at)
    taken, where = margins["steps of w on one part: most"]
    assert taken == len(steps) > cf.STEPS and f"subinterval {at}," in where
    assert margins["w' - M w - g over |w'| + |M w + g|: smallest"][0] > 0
    piece, _, count = results[0].part(at, 0)
    assert sum(steps) == Fraction(float(results[0].time_width(piece))) / count  # powers of 2 apart, so the floats are exact here
    monkeypatch.setattr(cf, "HALVINGS", 0)  # as it was before
    with pytest.raises(Rejected, match=f"subinterval {at},.*no bound found"):
        march(results, known, exchange, at)


@pytest.mark.parametrize("growth", [100, 1e6])
def test_where_no_w_exists_nothing_is_accepted(known, results, growth):
    """M = c [[1, 1], [1, 1]] on the first part: w is at least the solution of z' = M z + g from 0, so at least
    min(g) (exp(growth) - 1) / growth at the end of the part. That is outside of the tube, however the steps are chosen."""
    chain, rows = results
    row, (piece, _, count) = rows[0][0], chain.part(0, 0)
    g = (row["inverse"] @ row["d"]).min() * float(chain.time_width(piece)) / count
    assert math.log(g / growth) + growth - 1 > math.log(row["rho"].max())
    with pytest.raises(Rejected, match="subinterval 0,.*(leave the tube|not positive|no bound found)"):
        march(results, known, lambda length: np.full((2, 2), growth / 2 / length), 0)


# --- Hydrogen ---

needs_h2 = pytest.mark.skipif(not all(p.exists() for p in H2_FILES), reason="mechanism not downloaded")


@pytest.fixture(scope="module")
def hydrogen():
    """The start of the committed certificate: T first falls, and is back at T0 + 1e-5 K after about a sixth of the delay."""
    c = json.loads((HERE / "certificates" / "hydrogen-1100K.json").read_text())
    now, rise = 0, Fraction(1, 10**5)
    for k, piece in enumerate(c["pieces"]):
        c["a"], now = now, now + piece["length"]
        if Fraction(sum(piece["p"][0]), 2**c["e"][0]) - Fraction(c["problem"]["t0"]) > rise:
            break
    c["problem"]["rise"], c["b"] = "0.00001", now
    count = sum(len(p["cuts"]) for p in c["pieces"])
    c["pieces"] = c["pieces"][:k + 1]
    kept = cf.DEGREE * sum(len(p["cuts"]) for p in c["pieces"]) + 1
    c["frames"]["data"] = cf.pack(cf.unpack(c["frames"]["data"], cf.DEGREE * count + 1, len(c["size"]))[:kept])
    return c


@needs_h2
def test_hydrogen_passes(hydrogen):
    a, b, margins = cf.check(hydrogen, *sources(H2_FILES), jobs=2)
    assert 1e-5 < a < b < 2.1e-5
    assert margins["bound of |x - p| over the tube: largest"][0] < 1e-9


@needs_h2
def test_each_file_is_opened_once(hydrogen, tmp_path):
    path = tmp_path / "certificate.json"
    path.write_text(json.dumps(hydrogen))
    code, out, opened = run_and_count(HERE / "check_frame.py", path, *H2_FILES, "--jobs", "2")
    assert code == 0 and out.startswith("VERIFIED"), out
    assert list(opened.values()) == [1, 1, 1], opened


@needs_h2
@pytest.mark.parametrize("key, value, message", [
    ("mechanism", "0" * 64, "not the files"), ("thermo", "0" * 64, "not the files"), ("t0", "1100.001", "leave the tube"),
    ("moles", {"h2": "2", "o2": "1.0001", "n2": "3.76"}, "leave the tube"), ("rise", "0", "rise"), ("rise", "NaN", "")])
def test_another_hydrogen_problem_is_rejected(hydrogen, key, value, message):
    c = copy.deepcopy(hydrogen)
    c["problem"][key] = value
    with pytest.raises(Rejected, match=message):
        cf.check(c, *sources(H2_FILES))


# --- The parts ---

def test_matrix_bound_contains_samples(known):
    """P^-1 (S^-1 J(y) S P - P') at corners and inside of the tube, for a tube wide enough to be seen."""
    rng, width, size = np.random.default_rng(2), 1e-2, np.array([2.0, 0.5])
    chain = cf.Chain(dict(known, size=[2.0, 0.5], tube=width), 2)
    ctx.prec = 160
    for k in (0, len(chain.where) // 2, len(chain.where) - 1):
        piece, j, parts = chain.part(k, 0)
        middle, half = cf.subinterval(j, parts)
        x = [p(cf.arb_poly([middle, half])).coeffs() for p in chain.polynomials[piece]]
        p = cf.frame_on(chain.nodes[4 * k:4 * k + 5], chain.bits, 0, 1)
        box, h = cf.boxes(x, chain.floor, width), half * chain.time_width(piece)
        (narrow, wide), shape, inverse, _ = cf.frame_bounds(jacobian, x, p, h, chain.size, [None, box])
        ps = np.array([[[float(v) for v in row] for row in m.tolist()] for m in p])
        seen = np.full((2, 2), -np.inf)
        for s in np.linspace(-1, 1, 9):
            at = np.tensordot(s**np.arange(5), ps, 1)
            slope = np.tensordot([i * s**max(i - 1, 0) for i in range(5)], ps, 1) / float(h)
            v = np.linalg.inv(at)
            assert (abs(at) <= shape * (1 + 1e-12)).all() and (abs(v) <= inverse * (1 + 1e-12)).all()
            center = np.array([float(sum(c * float(s)**i for i, c in enumerate(row))) for row in x])
            for _ in range(20):
                y = center + np.array([rho for _, rho in box]) * rng.choice([-1, 1, rng.uniform(-1, 1)], 2)
                m = v @ (np.array(jacobian(y), dtype=float) * size / size[:, None] @ at - slope)
                seen = np.maximum(seen, np.where(np.eye(2) > 0, m, abs(m)))
        slack = 1e-12 * FAST
        assert (seen <= wide + slack).all() and not (seen <= narrow + slack).all()


def test_weights_and_frames_are_exact():
    for k in range(40):
        found = cf.to_chebyshev([arb(0)] * k + [arb(1)])
        assert all(v.is_exact() for v in found) and sum(found, arb(0)) == 1  # T_k(1) = 1
    nodes = np.random.default_rng(3).integers(-2**40, 2**40, (9, 3, 3))
    assert (cf.unpack(cf.pack(nodes), 9, 3) == nodes).all()
    with pytest.raises(Rejected):
        cf.unpack(cf.pack(nodes), 8, 3)
    ctx.prec = 160
    whole, right = cf.frame_on(nodes[:5], 40, 0, 1), cf.frame_on(nodes[:5], 40, 1, 2)
    for part, at, node in ((whole, -1, 0), (whole, 1, 4), (right, -1, 2), (right, 0, 3), (right, 1, 4)):
        value = sum((m * arb(at)**k for k, m in enumerate(part)), cf.arb_mat(3, 3))
        assert all(v.overlaps(arb((int(w), -40))) and v.rad() < 1e-30 for v, w in zip(value.entries(), nodes[node].ravel()))
    assert enclose.ranges is cf.ranges


def test_decimals():
    for value in (Fraction(1, 3), Fraction(999999, 10**12), Fraction(1), Fraction(10**9 - 1, 10**20)):
        low, high = (Fraction(cf.decimal(value, 3, upward)) for upward in (False, True))
        assert low <= value <= high and high - low <= value / 500
