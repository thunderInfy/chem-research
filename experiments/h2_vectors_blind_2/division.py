"""Why our bound at R = 0.9 is 5.5e-9 below what our enclosures give in exact arithmetic, and not only rounded: one division in FLINT. 1 s.

    uv run python experiments/h2_vectors_blind_2/division.py > experiments/h2_vectors_blind_2/rerun/division

L = e0 + a^2 (v - a)/D with a = E - e0, v = rho - e0, D = a (v - a) + v tau. Only D is a wide ball, because of tau. The quotient is
computed as h2_check.py does it, by dividing by a ball for D, and compared with the exact one, at three precisions and for narrower balls."""
import json
from fractions import Fraction as F

from flint import arb, ctx, fmpq

from compare import HERE, enclosures


def ball(x, y=None):
    exact = arb(fmpq(x.numerator, x.denominator))
    return exact if y is None else exact.union(ball(y))


if __name__ == "__main__":
    own, R = enclosures(json.loads((HERE / "ours.json").read_text())["0.9"]), F(9, 10)
    E, (t0, t1), g, o = own["E"][0], own["tau"], own["g"][0], own["o"][0]
    e0, rho = 2 * g + 1 / R, 1 / R + min(g - F(1, 2), 2 * o)
    a, v = E - e0, rho - e0
    top, D0, D1 = a**2 * (v - a), a * (v - a) + v * t0, a * (v - a) + v * t1
    for bits, part in (64, 1), (256, 1), (1024, 1), (256, 2), (256, 4), (256, 8):
        ctx.prec = bits
        end = D0 + (D1 - D0) / part
        lost = (ball(top / end) - (ball(top) / ball(D0, end)).lower()).str(2, radius=False)
        print(f"{bits} bits, D with relative half width {float((end - D0) / (end + D0)):.1e}: the ball for the quotient reaches {lost} too low")
