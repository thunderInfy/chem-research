"""How far does the moving-frame bound reach for a family of mechanisms? Floats around enclosed parts, no proof, no certificate.

    uv run python experiments/vign1/family_frame.py CERTIFICATE.json [--every 32] [--tube relative] [--keep FILE.npz]

CERTIFICATE.json is one that certify.py writes (gri30, gri30-10atm, h2). It is only read, for its path, its subintervals and its frame.
The error is S P z, and z stays below the solution of

    z' = M z + delta g,    g = |P^-1| S^-1 G  (G: gross rates, family.py),    or the smaller  g = sum over r of |P^-1 S^-1 F_r Q_r|,

both valid (notes/ignition-family.md). The defect of the path, some 1e-26, is left out. M holds for a tube, and z must stay in it. Two
shapes of the tube rho_i:

    follow    rho_i = s max(b_i, FLOOR times the largest b_i of all times), where b_i is the bound of |e_i| for delta = 1 on this
              subinterval that M without a tube gives
    relative  rho_i = s max(|x_i|, floor_i), the shape in the certificates of check_frame.py

For each s, z is proportional to delta, so the largest delta that closes is the smallest of rho_i / (bound of |e_i| for delta = 1), and
the relative width of [a, b] is 2 (bound of T at the end) / (T' tau) times delta.

In floats: M is enclosed on every `every`-th subinterval only. On the others it is the M sampled at 3 points plus what the enclosure
and the tube added on the two enclosed neighbours, linear between them. G and |P^-1| are sampled at 3 points. A checker would need
bounds on the whole tube, so what it can reach is a little less."""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from flint import arb, arb_poly, ctx

sys.path.insert(0, str(Path(__file__).parent))
from chemcert.check import Rejected  # noqa: E402
import check_frame  # noqa: E402
from check import Model, subinterval  # noqa: E402
from closing import along  # noqa: E402
from collocation import Batch, batch  # noqa: E402
from enclose import frame_polynomial, split  # noqa: E402
from family import columns  # noqa: E402
from growth import comparison  # noqa: E402
from scaling import CASES, case_reactor  # noqa: E402

SCALES = {"relative": (1e-10, 1e-8, 3e-8, 1e-7, 3e-7), "follow": (1e-15, 1e-14, 1e-13, 3e-13, 1e-12)}
FLOOR = 1e-3  # without it the tube of a trace species is almost 0 at the start, and every small coupling fills it
POINTS = np.linspace(-1, 1, 3)


def polynomials(chain, k):
    """x on subinterval k in s in [-1, 1], half of its length in seconds, P there."""
    piece, position, depth, _ = chain.where[k]
    middle, half = subinterval(position >> (check_frame.DEEPEST - depth), 1 << depth)
    rows = [p(arb_poly([middle, half])) for p in chain.polynomials[piece]]
    most = max(len(row) for row in rows)
    x = np.array([[float(row[c]) for c in range(most)] for row in rows])
    nodes = chain.nodes[check_frame.DEGREE * k:check_frame.DEGREE * (k + 1) + 1] / 2.0**chain.bits
    return x, float(half * chain.time_width(piece)), frame_polynomial(nodes)


def sampled(reactor, size, parts, together=40):
    """For each subinterval, from the 3 points: M, both g, the largest |P|, the largest max(|x|). `together` subintervals per call."""
    at, out, n = reactor.at(float), [], len(POINTS)
    for first in range(0, len(parts), together):
        some = parts[first:first + together]
        values = np.concatenate([(x @ np.vander(POINTS, x.shape[1], increasing=True).T).T for x, _, _ in some])
        jacobians = batch(at.f, values)[1] / size[:, None] * size
        rates = columns(at, [np.array(v).view(Batch) for v in values.T])
        flows = np.zeros((len(values), len(size), len(rates)))
        for r, row in enumerate(rates):
            for i, v in enumerate(row):
                if isinstance(v, np.ndarray):  # the others are 0
                    flows[:, i, r] = v / size[i]
        for k, (_, half, p) in enumerate(some):
            here = slice(n * k, n * (k + 1))
            shape = np.tensordot(np.vander(POINTS, len(p), increasing=True), p, 1)
            slope = np.tensordot(np.vander(POINTS, len(p) - 1, increasing=True) * np.arange(1, len(p)), p[1:], 1) / half
            inverse = np.linalg.inv(shape)
            ms = [comparison(v @ (j @ q - d)) for v, j, q, d in zip(inverse, jacobians[here], shape, slope)]
            plain = (np.abs(inverse) @ np.abs(flows[here]).sum(2)[:, :, None])[:, :, 0]
            joint = np.abs(inverse @ flows[here]).sum(2)
            out.append((np.max(ms, 0), plain.max(0), joint.max(0), np.abs(shape).max(0), np.abs(values[here]).max(0)))
    return [np.array(v) for v in zip(*out)]


def enclosed(model, chain, k, piece_of_k, scales, shape):
    """M for each tube s * shape, s in scales, on subinterval k, the largest over the parts of the certificate; NaN where it is refused."""
    x, half, p = piece_of_k
    n, parts = len(x), chain.where[k][3]
    found = np.full((len(scales), n, n), -np.inf)
    for u, v in split(x, p, parts):
        u = [[arb(float(c)) for c in row] for row in u]
        try:
            saved, ctx.prec = ctx.prec, check_frame.BITS
            middle = [value for value, _ in check_frame.boxes(u, chain.floor, 0)]
            tubes = [[(value, arb(float(s * rho))) for value, rho in zip(middle, shape)] for s in scales]
            ms, *_ = check_frame.frame_bounds(lambda y: model.at.f(y, True)[1], u, [check_frame.matrix(m) for m in v],
                                              arb(half / parts), chain.size, tubes)
        except (Rejected, ArithmeticError) as error:
            print(f"subinterval {k}: refused, {error}", flush=True)
            return found * np.nan
        finally:
            ctx.prec = saved
        found = np.maximum(found, ms)
    return found


def between(near, some, found):
    """M for all subintervals from the enclosed ones."""
    extra = found - near[some][:, None]
    all_of_them = np.arange(len(near))
    right = np.clip(np.searchsorted(some, all_of_them), 1, len(some) - 1)
    a, b = np.array(some)[right - 1], np.array(some)[right]
    weight = np.clip((all_of_them - a) / (b - a), 0, 1)[:, None, None, None]
    return near[:, None] + (1 - weight) * extra[right - 1] + weight * extra[right]


def bounds(ms, g, lengths, shapes, size):
    """Bounds of |e_i| on each subinterval and of |T error| at the end, for delta = 1."""
    z, out = np.zeros(len(size)), []
    for m, v, h, shape in zip(ms, g, lengths, shapes):
        z, top = along(m, v, h, z)
        out.append(size * (shape @ top))
    return np.array(out), size[0] * (shapes[-1][0] @ z)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("certificate")
    parser.add_argument("--every", type=int, default=32)
    parser.add_argument("--tube", choices=SCALES, default="follow")
    parser.add_argument("--keep", help="store the samples here, or read them if the file exists; M goes to a second file")
    args = parser.parse_args()
    certificate = json.loads(Path(args.certificate).read_text())
    problem = certificate["problem"]
    case = next(name for name, (_, t0, pressure, moles, _) in CASES.items() if name != "gri30-c2"
                and (float(t0), float(pressure), set(moles)) == (float(problem["t0"]), float(problem["pressure"]), set(problem["moles"])))
    reactor, begin = case_reactor(case), time.process_time()
    model, names = Model(reactor), ["T", *reactor.free]
    chain = check_frame.Chain(certificate, len(names))
    size, count = np.array([float(v) for v in chain.size]), len(chain.where)
    parts = [polynomials(chain, k) for k in range(count)]
    if args.keep and Path(args.keep).exists():
        stored = np.load(args.keep)
        near, plain, joint, shapes, largest = [stored[f"arr_{i}"] for i in range(5)]
    else:
        near, plain, joint, shapes, largest = sampled(reactor, size, parts)
        if args.keep:
            np.savez(args.keep, near, plain, joint, shapes, largest)
    lengths = np.array([2 * half for _, half, _ in parts])
    print(f"{case}: {count} subintervals, sampled in {time.process_time() - begin:.0f} CPU s", flush=True)
    scales, tube = SCALES[args.tube], np.maximum(largest, chain.floor)
    if args.tube == "follow":
        tube = bounds(near, joint, lengths, shapes, size)[0]
        tube = np.maximum(tube, FLOOR * tube.max(0))
    some, begin = sorted({*range(0, count, args.every), count - 1}), time.process_time()
    found = np.array([enclosed(model, chain, k, parts[k], scales, tube[k]) for k in some])
    if args.keep:
        np.savez(f"{args.keep}.{args.tube}.npz", some=some, found=found, tube=tube)
    good = np.isfinite(found).all((1, 2, 3))
    print(f"M enclosed on {good.sum()} of {len(some)} chosen subintervals, {time.process_time() - begin:.0f} CPU s; for all it would "
          f"be about {(time.process_time() - begin) * count / len(some):.0f} CPU s", flush=True)
    ms = between(near, [k for k, ok in zip(some, good) if ok], found[good])
    tau = lengths.sum()
    slope = float(reactor.at(float).f(list(parts[-1][0].sum(1)))[0])
    times = np.append(0, np.cumsum(lengths))
    for title, g in ("|P^-1| S^-1 G", plain), ("sum of |P^-1 S^-1 F_r Q_r|", joint):
        print(f"g = {title}\n{'tube s':>9} {'relative width / delta':>23} {'largest delta':>14} {'width there':>12}   decided by")
        for n, s in enumerate(scales):
            bound, end = bounds(ms[:, n], g, lengths, shapes, size)
            ratio = bound / tube
            k, i = np.unravel_index(ratio.argmax(), ratio.shape)
            delta, width = s / ratio[k, i], 2 * end / slope / tau
            second = np.sort(ratio.max(0))[-2]
            print(f"{s:9.0e} {width:23.3g} {delta:14.2e} {delta * width:12.2e}   {names[i]} at {times[k]:.2e} s "
                  f"(next variable {second / ratio[k, i]:.2f}, T {ratio[:, 0].max() / ratio[k, i]:.1e} of it)", flush=True)


if __name__ == "__main__":
    main()
