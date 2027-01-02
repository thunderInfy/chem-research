"""The global condition resolved by the number n of excited electron pairs per cell (lattice-periodic states only); floats, not a proof.

    uv run experiments/lda_modified_gap/filling.py NAME ECUT M [weak]      weak: the kinetic constant K_WEAK, and more shares

For every n in (0, N]: the lowest levels of Q(H - sT - U)Q filled up to n, minus the highest levels of P(H + v c rho^(1/3))P filled up
to n, where the price v(x) uses rho_A/rho <= abar(x; n). Positive at every n: P is the global minimiser among lattice-periodic states
(Theorem 3 of notes/lda-lower-bound.md). Ry per pair; the smallest value of (difference)/n is the margin.
"""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(name, "1")

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import scipy.interpolate as si
import scipy.linalg as sl

HERE = Path(__file__).resolve().parent
SHARES, RAISE = (0.16, 0.2, 0.25), (0.0, 0.1, 0.3)
MORE = (0.3, 0.35)                                         # a smaller kinetic constant moves the best share up


def study():
    spec = importlib.util.spec_from_file_location("lda_modified_gap_study", HERE / "study.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def prices(h):
    """Interpolated v(u, abar) = sup over 0 < a <= abar and b with s <= 1 of (h(s) - u b)/a, s = |sqrt(1-a) - sqrt(b)|."""
    a = np.concatenate([np.geomspace(1e-5, 0.02, 60), np.linspace(0.02, 1, 100)[1:]])
    t = np.concatenate([[0], np.geomspace(1e-7, 2, 3000)])[None]
    s = np.abs(np.sqrt(1 - a)[:, None] - t)
    u = 8 / 9 + np.concatenate([[0], np.geomspace(1e-4, 20, 50)])
    hs = np.where(s <= 1, h(s), -np.inf)
    table = np.array([np.maximum.accumulate((hs - x * t**2).max(1) / a) for x in u])
    f = si.RegularGridInterpolator((np.log(u - 8 / 9 + 1e-5), np.log(a)), table, bounds_error=False, fill_value=None)
    return lambda u, abar: f(np.stack([np.log(np.clip(u - 8 / 9, 0, 20) + 1e-5), np.log(np.clip(abar, 1e-5, 1))], -1))


def filled(levels, weight, n):
    """Sum of the lowest levels, each holding at most its k-point's weight, filled up to n."""
    e = np.concatenate(levels)
    c = np.concatenate([np.full(len(x), y) for x, y in zip(levels, weight)])
    order = np.argsort(e)
    return float((e[order] * np.diff(np.minimum(np.cumsum(c[order]), n), prepend=0)).sum())


def wave(c, n, x):
    box = np.zeros(c.G2.size)
    box[c.index(n)] = x
    return np.fft.fftn(box.reshape(c.shape)).ravel()


def main(name, ecut, m, weak=False):
    st = study()
    K = st.iq.K_WEAK if weak else st.iq.K_LT
    c = st.crystal(name, ecut, m)
    weight, W, rho = c.sizes / c.sizes.sum(), c.W, c.rho_real()
    third, v = st.CX * rho ** (1 / 3), prices(st.iq.h)
    data, ratio = [], []
    for k in c.ks:
        n, T, H = c.hamiltonian(k, W)
        e, U = np.linalg.eigh(H)
        waves = np.stack([wave(c, n, U[:, i]) for i in range(c.N)])
        data.append((n, T, e, U, waves))
    for j in np.stack(np.meshgrid(*(np.arange(m),) * 3, indexing="ij"), -1).reshape(-1, 3):      # the whole grid: 2 P_k(x,x)/rho(x)
        n, _, H = c.hamiltonian(np.where(j > m / 2, j - m, j) / m, W)
        U = sl.eigh(H, subset_by_index=[0, c.N - 1])[1]
        ratio.append(sum(c.real_space(c.density(n, U[:, i])) for i in range(c.N)).ravel() / c.omega)
    ratio = np.stack(ratio)
    print(f"   density from the whole grid against the symmetrised one: {abs(ratio.mean(0) - rho.ravel()).max():.1e}", flush=True)
    ratio = np.sort(ratio / ratio.mean(0), axis=0)[::-1]
    part, M = np.concatenate([np.zeros((1, rho.size)), np.cumsum(ratio, 0) / len(ratio)]), float(ratio[0].max())

    def abar(n):
        """A_k <= min(1, Tr A_k) P_k, so rho_A/rho at x is at most the sum of the largest 2 P_k(x,x)/rho(x) over a share n of the zone."""
        y = min(n, 1.0) * len(ratio)
        i = min(int(y), len(ratio) - 1)
        return part[i] + (y - i) * (part[i + 1] - part[i])

    ns = np.concatenate([[1e-9, 0.01, 0.03], np.linspace(0.06, 1, 21)]) * c.N
    # interval [n_i, n_(i+1)]: price of its right end, filling of its left end; enough because, at a fixed price, the difference is
    # convex in n and 0 at n = 0, so that difference/n does not decrease
    ends = [*ns[1:], ns[-1]]
    best = np.full(len(ns), -np.inf)
    chosen = [None] * len(ns)
    for s in SHARES + MORE * weak:
        U0 = 2 * st.iq.potential(rho, s, K)
        for up in RAISE:
            u = np.maximum(U0 / np.maximum(third, 1e-12), 8 / 9 + up)
            F, empty = c.coefficients(u * third), []
            for n, T, e, U, _ in data:
                Q = U[:, c.N:]
                R = np.diag(e[c.N:]) - s * Q.T @ (T[:, None] * Q) - Q.T @ c.matrix(F, n) @ Q
                empty.append(sl.eigvalsh(R, subset_by_index=[0, min(4 * c.N + 8, len(R) - 1)]))
            for i, x in enumerate(ns):
                price = v(u.ravel(), abar(ends[i])).reshape(u.shape)
                hold = (np.minimum(price, 1 / 3) * third).ravel() / rho.size
                full = [-np.linalg.eigvalsh(np.diag(e[: c.N]) + (z.conj() * hold) @ z.T) for _, _, e, _, z in data]
                value = (filled(empty, weight, x) + filled(full, weight, x)) / x
                if value > best[i]:
                    best[i], chosen[i] = value, (s, up)
        print(f"   share {s}: margin so far {best.min():.4f} at n = {ns[best.argmin()]:.3f}", flush=True)
    return {"M (float)": M, "margin": float(best.min()), "at n": float(ns[best.argmin()]),
            "by n": {f"{x:.2f}": [round(float(y), 4), *z] for x, y, z in zip(ns, best, chosen)}}


if __name__ == "__main__":
    os.nice(19)
    name, ecut, m, weak = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4:] == ["weak"]
    result = main(name, ecut, m, weak)
    path = HERE / "results.json"
    table = json.loads(path.read_text()) if path.exists() else {}
    table[f"filling {name} {ecut:g} {m}" + " weak" * weak] = result
    path.write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")
    print(json.dumps(result, indent=1))
