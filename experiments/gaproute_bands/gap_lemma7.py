"""Lemma 7 of notes/gap-route-general.md at one vertex, for any crystal and any finite block, in matrices with an error radius.

The block is ordered with J first. All of its hypotheses at the vertex are one inequality.

One matrix (used here, not written in the notes). Let F be the real symmetric matrix on J + I with the blocks

    F_II = A,   F_IJ = B,   F_JJ = diag(|G+k_i|^2 - alpha)_J + v_JJ + Z_JJ - E_JJ/c + T T^T / 2

of the lemma. If F - s 1_J > 0 (1_J: the identity on J, 0 on I) for some s >= 0, then A >= a > 0 and, with X = A^-1 B, W >= s >= 0.
Proof. A is a diagonal block of F - s 1_J, so its lowest eigenvalue a is > 0. With this X the residual B - AX is 0, and
X^T B + B^T X - X^T A X = B^T A^-1 B, so W = F_JJ - B^T A^-1 B, the Schur complement of A in F; that of F - s 1_J is W - s, and it is > 0. QED

A smaller c (also used here). E = v_PQ v_QP >= 0, so replacing c by c' with 0 < c' <= c lowers F: positivity with c' is enough.
"""
from dataclasses import dataclass

import numpy as np
from flint import arb
from gap_floats import Mat, above, positive, up
from gap_model import Bad, need
from scipy.linalg import cho_factor, cho_solve, eigh

HEIGHT = 100.0                                                              # T T^T / 2 = HEIGHT times nearly a projection
SHIFT = 2.0**-20                                                            # for `positive`: far above rounding, far below the margins


@dataclass
class Form:
    """F without T T^T / 2, the number of waves in J, and a lower bound c' of c (a float)."""
    F: Mat
    J: int
    c: float


def below(x):
    return -above(-x)


def leak(v, v2):
    """E = (v^2)_PP - v_PP^2 (Mat), >= 0. v2 is the block of the square of the WHOLE v, so E contains every path through Q."""
    square = v @ v
    return v2 + Mat(-square.M, square.e)


def form(diagonal, J, v, E, plus, minus, c):
    """F of the module's docstring without T T^T / 2. All arguments as in Lemma 7:
    diagonal  |G+k_i|^2 - alpha on J, x_G - alpha on I (Mat)
    v, E      v_PP and `leak` (Mat)
    plus      a matrix R (Mat) with R R^T = (1 - eta) (V_+)_PP, or None if V_+ = 0
    minus     a matrix R (Mat) with R R^T = (1 + zeta) (V_-)_PP, or None if V_- = 0
    c         the ball X_Q - b - alpha - r"""
    c = below(c)
    need(c > 0, f"c > 0 (c = {c:.6g})")
    F = v + E.times(-1 / arb(c)) + diagonal
    if plus is not None:
        F = F + plus @ plus.T
    if minus is not None:
        x = minus @ minus.T
        F = F + Mat(-x.M, x.e)
    return Form(F, J, c)


def schur(f, T=None):
    """W in plain floats, for guesses only; None if the block of I is not positive."""
    M, J = (f.F.M + f.F.M.T) / 2, f.J
    try:
        factor = cho_factor(M[J:, J:])
    except np.linalg.LinAlgError:
        return None
    W = M[:J, :J] - M[J:, :J].T @ cho_solve(factor, M[J:, :J])
    return (W + W.T) / 2 + (0 if T is None else T @ T.T / 2)


def frame(f, n):
    """A guess of T: the n lowest vectors of W, times sqrt(2 HEIGHT), rounded to multiples of 2^-20 (exact floats)."""
    W = schur(f)
    need(W is not None, "A > 0 (at the point where T is made)")
    low = eigh(W, subset_by_index=[0, n - 1])[1]
    return np.round(low * np.sqrt(2 * HEIGHT) * 2.0**20) / 2.0**20


def vertex(f, T, n):
    """Proves the hypotheses at this vertex for the real matrix T (exact floats, rows J, at most n columns) and returns the proved lower bound
    s >= 0 of the lowest eigenvalue of W ("margin") and of that of A, or raises Bad."""
    need(T.ndim == 2 and T.shape[0] == f.J and T.shape[1] <= n and np.isfinite(T).all(), "T has n columns on J")
    W = schur(f, T)
    need(W is not None, "A > 0")
    guess = float(eigh(W, eigvals_only=True, subset_by_index=[0, 0])[0])
    t = np.zeros((len(f.F.M), T.shape[1]))
    t[:f.J] = T
    square = Mat(t) @ Mat(t).T
    F = f.F + Mat(square.M / 2, up(square.e / 2))                            # halving is exact but for underflow
    for s in (float(np.float32(0.99 * guess)), 0.0) if guess > 0 else (0.0,):
        d = np.zeros(len(F.M))
        d[:f.J] = -s
        low = positive(F + Mat(np.diag(d)), min(SHIFT, guess / 1000) if guess > 0 else SHIFT)
        if low is not None:
            return {"margin": s, "guess": guess, "a >=": low}
    raise Bad(f"W >= 0 (lowest eigenvalue about {guess:.6g})")

