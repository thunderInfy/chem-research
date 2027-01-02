"""Lemma 2 of notes/lda-certificate.md on random matrices, and its supercell example: the numbers, mutations of each constant, and the bounds
against the actual integrals of small cases in floats."""

import importlib.util
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

PATH = Path(__file__).resolve().parents[1] / "experiments" / "lda_certificate" / "supercell_example.py"
spec = importlib.util.spec_from_file_location("supercell_example", PATH)
ex = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ex)


def falls_by_70(waves=ex.WAVES, level=ex.LEVEL, spacing=ex.SPACING):
    """The energy falls by more than 70: gain > linear + Hartree + 70, compared as cubes."""
    return ex.gain_cubed_low(waves, spacing) > (ex.linear_cost(level) + ex.hartree_high(spacing) + 70) ** 3


def test_numbers_of_the_note():
    assert Fr(314159, 100000) < ex.PI_LOW < ex.PI_HIGH < Fr(355, 113)
    assert (ex.WAVES, ex.LEVEL, ex.SPACING, ex.NU, ex.KAPPA) == (10**15, 2, 10, Fr(1, 4), Fr(1, 2))
    assert ex.margin_holds(ex.LEVEL) and ex.margin_holds(ex.PI_LOW**2 / 2)
    assert ex.linear_cost() == 4
    assert Fr(206, 1000) < ex.hartree_high() < Fr(21, 100)
    assert 75**3 < ex.gain_cubed_low() < 76**3
    # the closed form 81 2^32 m / (32000 pi^33)
    assert ex.gain_cubed_low() == Fr(81 * 2**32 * ex.WAVES, 32000) / ex.PI_HIGH**33
    assert falls_by_70()


def test_changed_constants_fail():
    assert not falls_by_70(waves=ex.WAVES // 2)
    assert not falls_by_70(level=Fr(3))
    assert not falls_by_70(spacing=11)
    assert ex.hartree_high(spacing=9) > Fr(21, 100)  # a smaller spacing still lowers the energy, with another Hartree bound
    assert ex.gain_cubed_low(waves=100) == 0  # the peak is too low for the factor 1/2
    assert not ex.margin_holds(Fr(3, 2))
    assert not ex.margin_holds(ex.LEVEL, kappa=Fr(1))


def test_bounds_against_integrals():
    """L = 1 and L = 3 with few waves: Hartree sum over all modes, exchange gain by quadrature."""
    c, waves, spacing = 0.75 * (3 / np.pi) ** (1 / 3), 3000, ex.SPACING
    h = np.arange(1, waves)
    for size in (1, 3):
        offsets = np.arange(-(size - 1), size)
        weight = (size - abs(offsets)) / size**2  # Fourier coefficients of the one-dimensional packet density
        total = 0.0
        for a, wa in zip(offsets, weight):
            for b, wb in zip(offsets, weight):
                for d, wd in zip(offsets, weight):
                    square = (2 * np.pi) ** 2 * ((a / size + spacing * h) ** 2 + (b / size) ** 2 + (d / size) ** 2)
                    total += 2 * np.sum((2 * wa * wb * wd * (1 - h / waves)) ** 2 * 4 * np.pi / square)
        hartree = 0.5 * size**3 * total
        assert 0 < hartree < float(ex.hartree_high(spacing))
    # L = 1: the density is 2|S|^2, of period 1/spacing in x_1. The integrand is a smooth function of the grid step.
    points = 16 * waves
    t = (np.arange(points) + 0.5) / points
    peak = (np.sin(np.pi * waves * t) / np.sin(np.pi * t)) ** 2 / waves
    assert abs(peak.mean() - 1) < 1e-9
    gain = c * 2 ** (4 / 3) * np.mean(peak ** (4 / 3) - 4 * peak / 3 + 1 / 3)
    bound = float(ex.gain_cubed_low(waves, spacing)) ** (1 / 3)
    assert 0 < bound < gain


def residual_ratio(rng):
    """Lemma 2 for one random matrix: weighted residual / its bound without the inverse Gram matrix (X = 0)."""
    size, rank = 7, 2
    frame = np.linalg.qr(rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size)))[0]
    basis, empty = frame[:, :rank], frame[:, rank:]
    diagonal = np.diag(10 ** rng.uniform(-1, 1, size))
    positive = rng.normal(size=(size - rank, size - rank)) * rng.choice([0, 0.1, 1])
    block = empty.conj().T @ diagonal @ empty + positive @ positive.T  # K >= QDQ on the range of Q
    coupling = rng.normal(size=(size - rank, rank)) + 1j * rng.normal(size=(size - rank, rank))
    occupied = np.diag(rng.normal(size=rank))
    h = (empty @ block @ empty.conj().T + basis @ occupied @ basis.conj().T
         + empty @ coupling @ basis.conj().T + basis @ coupling.conj().T @ empty.conj().T)
    u = basis @ (np.eye(rank) + 0.2 * rng.normal(size=(rank, rank)))  # not orthonormal
    eps = np.linalg.norm(u.conj().T @ u - np.eye(rank), 2)
    if eps >= 0.95:
        return 0.0
    r = h @ u - u @ (rng.normal(size=(rank, rank)) if rng.random() < 0.5 else np.linalg.lstsq(u, h @ u, rcond=None)[0])
    left = np.trace(coupling.conj().T @ np.linalg.solve(block, coupling)).real
    right = np.trace(r.conj().T @ np.linalg.solve(diagonal, r)).real / (1 - eps)
    return left / right


def test_residual_bound_without_inverse_gram_matrix():
    rng = np.random.default_rng(420)
    ratios = [residual_ratio(rng) for _ in range(3000)]
    assert 0.5 < max(ratios) <= 1 + 1e-9
