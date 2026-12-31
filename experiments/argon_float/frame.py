"""The trial frame of notes/gap-route-general.md for fcc argon in reduced Hartree-Fock (no exchange, no correlation), in floats: nothing
here is an enclosure.

    uv run python experiments/argon_float/frame.py columns LABEL K TOP STEPS        snapshots and columns, to scratch-argon/
    uv run python experiments/argon_float/frame.py R LABEL K TOP STEPS POINTS RS DEGREES   the residual integral R, all waves counted
    uv run python experiments/argon_float/frame.py density LABEL K TOP STEPS POINTS R DEGREES SIGMA   its density against that of run SIGMA

LABEL: a run of scf.py, which gives the density and v. K: the sphere of the columns. TOP: columns kept. STEPS: STEPS + 1 Lobatto points
per axis of every wedge carry a snapshot. POINTS: Gauss points per axis for the integrals. RS: 100,160,..; DEGREES: exact (the frames of
the r columns themselves) or 8-6-4,10-8-6,..; every r is taken with every entry. R is computed in one piece at each setting.
"""
import json
import sys
import time

import numpy as np

import scf
from scf import fl

fl.Sphere = scf.Sphere                                                        # the same sphere, faster transforms
REACH = 30.0                                                                  # the projectors are cut here: exp(-r^2 q^2 / 2) = 2e-20


class Columns(fl.Columns):
    """`Columns` of ../gaproute_general, kept on disk, with the rows |G| > REACH of the constant part of HU held as a Gram matrix."""

    def __init__(self, label, K, top, steps):
        self.c = scf.load(label, False)
        path = scf.SCRATCH / f"columns-{label}-{K:g}-{top}-{steps}.npz"
        if path.exists():
            z = np.load(path)
            self.U, self.sigma, self.snapshots = z["U"], z["sigma"], int(z["snapshots"])
            self.s, self.wedges = scf.Sphere(self.c, K, self.c.Q), fl.wedges(self.c)
            H0 = self.s.potential(self.U, "far")
            H0[:len(self.U)] += (self.s.G**2).sum(1)[:, None] * self.U
            self.h0 = self.U.T @ H0[:len(self.U)]
            self.h1 = [2 * self.U.T @ (self.s.G[:, a, None] * self.U) for a in range(3)]
        else:
            super().__init__(self.c, K, self.c.Q, top, steps)
            H0 = self.H0
            np.savez(path, U=self.U, sigma=self.sigma, snapshots=self.snapshots, waves=self.s.n, K=K)
        self.near = len(self.c.ball(REACH**2)[0])
        rest = H0[self.near:]
        self.far = rest.T @ rest
        self.H0 = H0[:self.near].copy()
        self.waves = self.s.big[:self.near]

    def full(self, k, C):
        """H(k) U C on |G| <= REACH; what lies beyond is `far`."""
        near, r = len(self.s.n), len(C)
        out = self.H0[:, :r] @ C
        P, h = self.s.beta(self.waves, k)
        overlap = P[:near].T @ self.U[:, :r]
        out[:near] += (2 * (self.s.G @ k) + k @ k)[:, None] * (self.U[:, :r] @ C)
        return out + P @ (h @ (overlap @ C))

    def frames(self, r, degrees, x):
        """The frames at the points x of the unit cube, for every wedge: exact in the columns, or interpolated polynomials."""
        for w in self.wedges:
            centre = fl.place(w, np.array([[0.6, 0.6, 0.5]]))[0][0]
            ref = np.linalg.eigh(self.reduced(centre, r))[1][:, :self.c.N]

            def frame(k):
                Y = np.linalg.eigh(self.reduced(k, r))[1][:, :self.c.N]
                a, _, b = np.linalg.svd(Y.T @ ref)
                return Y @ (a @ b)

            k, density = fl.place(w, x)
            if degrees is None:
                yield k, density, np.stack([frame(y) for y in k])
            else:
                values = np.stack([frame(y) for y in fl.place(w, fl.cube(*map(fl.lobatto, degrees)))[0]])
                values = values.reshape(*(m + 1 for m in degrees), r, self.c.N)
                L = [fl.interpolation(m, x[:, i]) for i, m in enumerate(degrees)]
                yield k, density, np.einsum("pa,pb,pc,abcrn->prn", *L, values, optimize=True)

    def residual(self, r, degrees, points):
        """R (all waves), its part on |G| <= K, q, eps, the range of M and B0, with exact projectors."""
        N, (x, weight), begin = self.c.N, fl.gauss(points), time.process_time()
        R = inside = q = eps = total = B = 0.0
        top, low, near = -np.inf, np.inf, len(self.s.n)
        far = self.far[:r, :r]
        for k, density, frames in self.frames(r, degrees, x):
            for y, t, C in zip(k, weight * density, frames):
                HU, S = self.full(y, C), C.T @ C
                C_H = self.U[:, :r].T @ HU[:near]                             # in the columns
                M = C.T @ C_H
                M = (M + M.T) / 2
                rest = HU[:near] - self.U[:, :r] @ (C @ M)
                here, F = (rest**2).sum(), S - np.eye(N)
                e = np.linalg.eigvalsh(M)
                inside += t * here
                R += t * (here + (HU[near:]**2).sum() + np.einsum("ij,ik,kj->", C, far, C, optimize=True))
                q += t * (F**2).sum()
                B += t * 2 * np.trace(M - F @ M)
                total += t
                eps, top, low = max(eps, np.linalg.norm(F, 2)), max(top, e[-1]), min(low, e[0])
        half = 0.5 * self.c.dual2(self.c.rho)
        return {"r": r, "degrees": degrees or "exact", "Gauss points per axis": points, "R": R / total, "R inside": inside / total,
                "q": q / total, "eps": eps, "top": top, "bottom": low, "B0": B / total - half, "CPU s": round(time.process_time() - begin)}

    def density(self, r, degrees, points, sigma):
        """0.5 || sigma - s ||_h^2 for s the density of the trial state C (2 - S) C*, integrated with the Gauss points, and sigma of a run."""
        x, weight = fl.gauss(points)
        total = volume = 0.0
        for k, density, frames in self.frames(r, degrees, x):
            for t, C in zip(weight * density, frames):
                e, V = np.linalg.eigh(2 * np.eye(self.c.N) - C.T @ C)
                total, volume = total + t * self.s.density(self.U[:, :r] @ (C @ V * e**0.5)), volume + t
        F = np.zeros(self.c.shape)
        F.ravel()[self.c.index(self.s.nv)] = total[fl.at(self.s.box["near"][0], self.s.nv)] / volume
        return 0.5 * self.c.dual2(self.c.symmetrise(F) - scf.load(sigma, False).rho)


def main(words):
    what, label, K, top, steps, *rest = words
    f = Columns(label, float(K), int(top), int(steps))
    if what == "columns":
        n = np.arange(20, len(f.sigma), 20)
        scf.save("columns", f"{label}, K = {K}, steps {steps}", {"snapshots": f.snapshots, "singular values": dict(zip(map(str, n), f.sigma[n]))})
        return
    if what == "density":
        points, r, d, sigma = rest
        value = f.density(int(r), None if d == "exact" else tuple(map(int, d.split("-"))), int(points), sigma)
        return scf.save("frame density", f"{label}, K = {K}, steps {steps}, r = {r}, {d}, {points} points", {"sigma": sigma, "density term": value})
    points, ranks, degrees = int(rest[0]), [int(x) for x in rest[1].split(",")], rest[2].split(",")
    for r in ranks:
        for d in degrees:
            row = f.residual(r, None if d == "exact" else tuple(map(int, d.split("-"))), points)
            scf.save("R", f"{label}, K = {K}, steps {steps}, r = {r}, {d}, {points} points", row)


if __name__ == "__main__":
    main(sys.argv[1:])
