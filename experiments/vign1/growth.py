"""How fast three error bounds grow along one ignition, compared with the error itself. Floats only, proves nothing.

    uv run python experiments/vign1/growth.py [--t0 1100] [--atm 1]

An error e obeys e' = J(t) e to first order. In a scaling D(t), printed below, the true growth from the start time to t is
the norm of D(t)^-1 Phi(t) D(start), Phi the propagator. The three bounds replace Phi by

  a) exp of the integral of the logarithmic norm (max norm) of J with the best fixed diagonal weights,
  b) the propagator of the comparison matrix: J_ii on the diagonal, |J_ij| elsewhere,
  c) moving orthogonal coordinates e = D0 Q(t) z that make the matrix B of z triangular (continuous QR), then b) for B.

Two scalings: `fixed` divides component i by its largest value on the trajectory; `local` by its value at that time, so it
shows relative errors. Growth of a bound in excess of the true growth is what the certificate has to pay for."""
import argparse
import os
import sys
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from chemcert.source import Source  # noqa: E402
from check import reactor_of  # noqa: E402
from search import H2_FILES, hydrogen  # noqa: E402


def comparison(j):
    m = np.abs(j)
    np.fill_diagonal(m, np.diag(j))
    return m


def triangular_generator(b):
    """The skew K with (B - K) upper triangular below the diagonal."""
    low = np.tril(b, -1)
    return low - low.T


def lognorm(j, w):
    return (comparison(j) @ w / w).max()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--t0", default="1100")
    parser.add_argument("--atm", default="1")
    parser.add_argument("--start", type=float, default=1e-8, help="s, radicals are zero at 0")
    args = parser.parse_args()
    files = [Source.read(path) for path in H2_FILES]
    reactor = reactor_of(hydrogen(files, args.t0, args.atm), *files)
    at = reactor.at(float)
    target = float(reactor.t0) + 400
    x0 = np.array([float(reactor.t0), *(float(reactor.start[n]) for n in reactor.free)])

    def event(t, x):
        return x[0] - target
    event.terminal = True
    size = np.array([1.0, *[1e-9] * (len(x0) - 1)])
    options = dict(method="Radau", rtol=1e-10, atol=1e-13 * size)
    path = solve_ivp(lambda t, x: at.f(x), (0, 1), x0, events=event, dense_output=True, **options)
    end = path.t[-1]
    grid = np.linspace(0, end, 400)[1:]
    values = np.array([path.sol(t) for t in grid])
    scale = np.abs(values).max(0)
    scale[0] = 400.0
    n = len(x0)

    def jac(t):
        return np.array(at.f(path.sol(t), True)[1]) / scale[:, None] * scale[None, :]

    print(f"{args.t0} K, {args.atm} atm: T0 + 400 K at {end:.9e} s; variables {reactor.variables}")
    print("largest values", " ".join(f"{s:.2e}" for s in scale))

    def rhs(t, y):
        phi, psi, q, z = y.reshape(4, n, n)
        j = jac(t)
        b = q.T @ j @ q
        k = triangular_generator(b)
        return np.concatenate([(j @ phi).ravel(), (comparison(j) @ psi).ravel(), (q @ k).ravel(),
                               (comparison(np.triu(b - k)) @ z).ravel()])

    start = args.start
    y0 = np.concatenate([np.eye(n).ravel(), np.eye(n).ravel(), np.eye(n).ravel(), np.eye(n).ravel()])
    marks = np.array([0.02, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.98, 1.0]) * end
    run = solve_ivp(rhs, (start, end), y0, method="LSODA", rtol=1e-8, atol=1e-12, t_eval=marks)

    # a) the best fixed weights: minimise the integral of the logarithmic norm
    times = np.linspace(start, end, 300)
    matrices = [jac(t) for t in times]

    def total(v, upto=None):
        w = np.exp(v)
        return np.trapezoid([lognorm(j, w) for j in matrices], times)
    best = min((minimize(total, s, method="Nelder-Mead", options=dict(maxiter=4000, maxfev=4000, xatol=1e-4, fatol=1e-4))
                for s in (np.zeros(n), np.log(path.sol(end) / scale + 1e-6))), key=lambda r: r.fun)
    weights = np.exp(best.x)
    rates = np.array([lognorm(j, weights) for j in matrices])
    print(f"{'t/end':>6} {'T':>8} | {'true':>9} {'a':>9} {'b':>9} {'c':>9} | local: {'true':>9} {'b':>9} {'c':>9} {'b/true':>8} "
          f"{'c/true':>8}")

    def norm(m):
        return np.abs(m).sum(1).max()
    first = np.array(path.sol(start)) / scale
    first[0] = 1 / 400
    for t, y in zip(run.t, run.y.T):
        phi, psi, q, z = y.reshape(4, n, n)
        bound = np.abs(q) @ z  # q = 1 at the start
        now = path.sol(t) / scale
        now[0] = 1 / 400
        a = np.exp(np.trapezoid(np.where(times <= t, rates, 0), times)) * weights.max() / weights.min()
        local = [norm(m / now[:, None] * first[None, :]) for m in (phi, psi, bound)]
        print(f"{t / end:6.2f} {path.sol(t)[0]:8.2f} | {norm(phi):9.2e} {a:9.2e} {norm(psi):9.2e} {norm(bound):9.2e} |        "
              f"{local[0]:9.2e} {local[1]:9.2e} {local[2]:9.2e} {local[1] / local[0]:8.1f} {local[2] / local[0]:8.1f}")
    eig = [np.sort(np.linalg.eigvals(jac(t)).real)[[0, -1]] for t in marks]
    print("eigenvalues (real parts), smallest and largest, 1/s:", " ".join(f"({a:.1e}, {b:.1e})" for a, b in eig))


if __name__ == "__main__":
    main()
