"""The rate of every direction (forward and backward apart), and the gross sums G of notes/ignition-family.md, section 3.

For a mechanism whose directions r carry constant factors theta_r in [1 - delta, 1 + delta], the right-hand side changes by at most
delta G_i, with G_i >= sum over r of |F_r,i| |Q_r|. reactor.py has these rates only inside its sum, so they are formed again here, from
the same functions; tests/test_ignition_family.py shows that their signed sum is Evaluator.f.

Trusted by check_family.py."""
import sys
from fractions import Fraction
from pathlib import Path

from chemcert.source import imports

sys.path.insert(0, str(Path(__file__).parent))
with imports(__name__):
    from reactor import D, exp, inverse, log


def directions(at, x):
    """[(line, backward, {species: net change}, rate)] at the point or box x, one entry per direction. at: an Evaluator."""
    q, zero = at.q, at.q(Fraction(0))
    t = x[0]
    c, *_ = at.amounts(x)
    i, ln_t = inverse(t), log(t)
    out = []
    for y in at.rates:
        kf = at._arrhenius(y["forward"], ln_t, i)[0]
        m = None if y["third"] is None else sum((e * c[n] for n, e in y["third"].items()), zero)
        if y["low"]:
            kf = at._falloff(y, D(kf, dict()), D(m, dict()), t, ln_t, i).v
        elif m is not None:
            kf = kf * m
        rates = [(kf, y["left"], False)]
        if y["thermal"]:
            ln_kc = sum((-(v * at._g(n, t, ln_t, i)[0]) for n, v in y["nu"].items()), zero)
            if y["kc"]:
                ln_kc = ln_kc + q(y["kc"]) * (at.ln_c0 - ln_t)
            rates.append((kf * exp(-ln_kc), y["right"], True))
        elif y["reverse"]:
            kr = at._arrhenius(y["reverse"], ln_t, i)[0]
            rates.append((kr if m is None else kr * m, y["right"], True))
        for rate, side, backward in rates:
            for n, order in side.items():
                for _ in range(int(order)):
                    rate = rate * c[n]
            out.append((y["line"], backward, {n: -v if backward else v for n, v in y["nu"].items()}, rate))
    return out


def columns(at, x):
    """For every direction, F_r Q_r in the variables of x: what this direction adds to f."""
    _, _, u, _, heat = at.amounts(x)
    over, zero = inverse(heat), at.q(Fraction(0))
    out = []
    for _, _, nu, rate in directions(at, x):
        energy = sum((u[n] * v for n, v in nu.items()), zero)
        out.append([-(energy * over * rate), *(nu[n] * rate if n in nu else zero for n in at.r.free)])
    return out


def gross(at, x):
    """G: for every variable the sum over the directions of |F_r,i Q_r|. A box x gives balls whose upper ends hold on the box."""
    zero = at.q(Fraction(0))
    return [sum((abs(v) for v in row), zero) for row in zip(*columns(at, x))]
