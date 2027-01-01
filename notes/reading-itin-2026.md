# Itin (2026) read against our Lemmas 6, 6' and 7

1 January 2027. A. Itin, "Packing the Bragg sphere: complete three-dimensional photonic band gaps at the refractive index of polymers (1.55)", [arXiv 2611.32789](https://arxiv.org/abs/2611.32789).
Read: **v2** (arXiv stamp 14 December 2026, title page 15 December), all 30 pages, main text pp. 1–7 and supplement pp. 8–30; **v1** (24 November), pp. 8–16 only. Pages and equations are those of v2.
Ours: Lemma 6 in [gap-route.md](gap-route.md) section 5; Lemmas 6' and 7 in [gap-route-general.md](gap-route-general.md) section 3 (Lemma 7 is the one with block and curvature together); C₂ in [gap-route-projectors.md](gap-route-projectors.md).
**[inference]** marks what we conclude and the paper does not say.

**Answer.** The plan of our mesh step is in the paper: one subspace per cell of k, corners, a Schur complement with Courant–Fischer. It is used there in floats for a finite plane-wave model. The infinite basis, the nonlocal projectors and the enclosed rounding are not there. We found no error in its cube test and none in our three lemmas.

## 1. What the paper does

- **System and operator.** Dielectric photonic crystals (bcc, fcc, sc). Maxwell's equations in the magnetic field, in plane waves: H_{ip,jq} = |k+G_i||k+G_j| η_ij (e_ip·e_jq), with η the inverse of the matrix of ε (Eq. S2, p. 9).
- **Basis.** Finite. The certificate uses one fixed set of waves for the whole zone, and η does not depend on k (p. 13). The cut-off error is not bounded: the certificate "concerns that model, not Maxwell's equations" (p. 3).
- **Floats.** All band computations. The gaps in the main text come from sampled k with an "empirical acceptance margin" (pp. 2–3). The cube certificate is "floating-point arithmetic, without interval enclosures" (p. 13). Eight designs pass it, with model gaps of 0.22 to 0.36 % and 87 610 to 285 865 cubes each (pp. 13–14).
- **Proof.** "the only rigorous statement remains the lower bound of S7" (p. 14): a lower bound on the index contrast that a gap of given width needs (Eq. S6, pp. 14–15). The cube test (Eq. S5, p. 14) comes with a short argument.
- **v1 against v2.** Eq. S5 is the same. v2 adds the condition ω_{n+p+1} ≥ Lr, which the lower bound needs. Cube counts and gaps agree.

**The cube test (p. 14), in short.** r is the largest distance from the centre, L = λ_max(η)^{1/2}. Z holds the p eigenvectors above the gap at the cube centre, B_a their first-derivative blocks and a_Z the size of the coupling. Then
ω²_{n+1} ≥ ½[m + f − √((f−m)² + 4r²a_Z²)], with m the least corner value of λ_min(Λ_Z + δ·B) and f = ω²_{n+p+1} − 2Lrω_{n+p+1}. A mirror formula bounds band n from above.

## 2. Step by step

| Step of ours | In the paper | Verdict |
|---|---|---|
| Cells cover the zone; a finite test gives the bound at every k | S5, p. 13: cubes over half the cell | same idea |
| One k-independent subspace of codimension ≤ n per cell, then min-max (6, 6', 7) | p. 14: orthogonal complement of the n lowest eigenvectors at the centre | special case, if J is the whole finite set: ours is {T\*f_J = 0} with any T of n columns |
| Two-block elimination (6, 7) | p. 14: "a Schur complement with Courant–Fischer" | same tool, scalar form: coupling and upper block enter by norms. Ours keeps W(k) as a matrix, with a free X and residual ‖B−AX‖²/a |
| Concavity in k, so vertices suffice (6, 6', 7) | p. 14: smallest eigenvalue of the affine block is concave, extremes at the 8 corners | same argument, there for a p × p block, here for all of J |
| \|k\|² taken out exactly, loss Σt_i\|k_i−k\|² (6, "Points to all k") | p. 14: second-order part is between 0 and L²\|δ\|²; dropped below, bounded above | different treatment, same role |
| Curvature C₂ of V_nl, raised threshold α (6', 7) | absent; M(k) is exactly quadratic and has no projectors | absent |
| Splitting V_nl = V₊ − V₋ with η, ζ (7) | absent | absent |
| Infinite set Q, with E = (v²)_PP − v_PP² and c_Q (6, 7) | absent; the higher bands of the finite model come from the speed limit | absent |
| Balls for rounding | absent, and said so (p. 13) | absent |
| Upper bound of band n on the cell | Eq. S5, second half | they have it in the test; we get it from the trial frame, outside these lemmas |

## 3. What could help us

These are ideas. None is worked out for our operator. **[inference]**

1. **Test at the centre.** One eigenproblem per cell and small corner matrices, in place of a full block check at every vertex. The price is the norm coupling, so the cells would probably have to be finer. Argon would gain little: its gap check has 24 cells and takes 121 s ([GAP.md](../experiments/gaproute_bands/GAP.md)).
2. **A speed limit.** Square roots of eigenvalues are L-Lipschitz in k (p. 13). For a local potential v ≥ −b we get the same in the infinite basis: √(λ_j(k)+b) is 1-Lipschitz, because ⟨u,(H(k)+b)u⟩ = ‖((k+G)u, √(v+b)u)‖² and only the first part moves, by |δ|‖u‖. This is a cheap independent cross-check, but coarse: alone it needs cubes of side 0.0025 in the paper, where the second-order test passes with 0.01 (p. 13). Projectors need an extra term.
3. **Both band edges from one test**, and **splitting only the cubes that fail**. Both matter for narrow gaps or where no good trial frame is at hand.

Their treatment of the square would not sharpen ours. When the cell has a circumcentre c, with radius R, dropping |k−c|² costs R² at every vertex. Our exact loss Σt_i|k_i−k|² equals R² − |k−c|², which is never more. **[inference]**

## 4. Errors and gaps

**In the paper: no error found in the cube test.** We derived both halves of Eq. S5 again by hand and compared them with direct diagonalisation of 40 small random models in floats (4800 comparisons, no violation; script not kept). This does not test `certify3d.py`. Three things are left unsaid **[inference]**:

- M(k) is quadratic in k in fixed Cartesian components, not in the transverse basis of Eq. S2, which turns with k. Then there are zero modes, and they must be counted apart from the bands.
- Using half the cell needs a wave set that is symmetric under G → −G.
- The size of the rounding error is not estimated.

The first two can be settled only with the program.

**In ours: none found.** We reread the statements and proofs of the three lemmas with this paper beside them. We did not audit the code again.

## 5. How to cite it

> Covering the Brillouin zone by cells, with one subspace per cell, an affine block tested at the corners and a Schur complement with Courant–Fischer, was used by Itin (2026, section S5, Eq. S5) in floating-point arithmetic for finite plane-wave models of photonic crystals. Our lemmas follow the same plan for a Schrödinger operator on the infinite plane-wave space, with nonlocal projectors and with rounding enclosed.

We may **not** claim: the cover by cells, the common subspace, the corner argument or the Schur complement as our idea, or that the paper leaves the points between mesh points open.
We may **not** cite it as a proof of a gap in Maxwell's equations. The steps marked "absent" in section 2 are absent from this paper; other work may have them (see the prior-art note).

## 6. Not read or not accessible

- `certify3d.py`: not public as far as we found. Data and code are "available from the author upon reasonable request" (pp. 6, 20). We did not ask. The author's site did not open (certificate error).
- v1 outside pp. 8–16.
- The works it cites, among them Hoang, Plum and Wieners (2009), which it names for computer-assisted proof in 2D (p. 13).
