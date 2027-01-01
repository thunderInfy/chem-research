# The mesh loss of the gap route: a quarter of the squared longest edge

*Status: the lemma is proved below. Its statements about our cells are tested in rational numbers by [`test_mesh_loss.py`](../tests/test_mesh_loss.py). What it would change is partly computed in floats and partly estimated, and is labelled so. No program, certificate or record was changed. Nobody has read the proof a second time.*

[Section 5 of the gap note](gap-route.md#5-the-gap-at-every-k) passes from the vertices k_i of a cell to all k = Σt_ik_i in it (t_i ≥ 0, Σt_i = 1) at the price

    S(k) = Σ t_i |k_i − k|²,

and bounds S by 3/8 of the squared longest edge on tetrahedra, and by 1/3 of it plus (π/(2cm_z))² on the prisms of hcp. Those bounds hold for every simplex. Our cells have right angles, and for them 1/4 is enough in both places.

The repository already uses the idea: the float program [`lemma7.py`](../experiments/argon_float/lemma7.py) has this loss as its option `ball`, tested on its cells in floats. And [`gaproute_steps`](../experiments/gaproute_steps/README.md) measured the loss in use as 1.5 times the exact maximum for fcc and 1.21 to 1.31 times for hcp. The lemma explains these ratios.

## The lemma

**Lemma.** (a) For every point c, Σt_i|k_i − c|² = S(k) + |k − c|². So if a ball of radius R contains all k_i, then S ≤ R² on the cell.

(b) Let E₁, …, E_d be mutually orthogonal, and let the vertices be the path v₀, v₁ = v₀ + E_{π(1)}/m, …, v_d = v_{d−1} + E_{π(d)}/m for a permutation π. Then v₀v_d is a longest edge, the ball with this edge as diameter contains the cell, and S ≤ |v_d − v₀|²/4 = Σ|E_i|²/(4m²). At the middle of that edge there is equality.

(c) Let the cell be the prism over a triangle as in (b), d = 2, with height h orthogonal to it. Then for *any* weights on the six vertices S ≤ |v₂ − v₀|²/4 + h²/4, with equality at the middle of a space diagonal v₀, v₂ + h.

*Proof.* (a) Expand |k_i − c|² = |k_i − k|² + 2(k_i − k)·(k − c) + |k − c|²; the weighted sum of the middle term is 0. (b) Take the E_i/m as axes of a box. Each vertex has coordinate 0 or 1 on each axis, v₀ has all 0 and v_d all 1. An edge is a partial sum of the E_i/m, so its square is the sum of some of the |E_i|²/m², at most the sum of all. Every corner of a box is at distance half the diagonal from its centre. Now use (a). With t₀ = t_d = ½, k is the centre and S is the squared half diagonal. (c) The prism has its vertices at corners of the box with the further axis h, so again all six lie on the sphere about the centre, with R² = (|v₂ − v₀|² + h²)/4. ∎

**Weights of the prism.** The gap note adds the two variances. This needs no product weights: for any six weights S is the planar sum with the weights added over top and bottom, plus the vertical sum with the weights added over the triangle, because the squared distance splits. The program chooses no weights at all. It tests W ≥ loss at the vertices, and the proof may use any convex representation of k. At the point of equality above, the two weights ½ are not a product.

**Where the hypotheses enter.** *Order and right angles.* The steps of the wedges in the order of the programs are orthogonal (tested exactly). In units of 2π/a, squared:

| wedge | \|E₁\|², \|E₂\|², \|E₃\|² | squared longest edge, m = 1 |
|---|---|---|
| fcc O L K W and O L U W | 3/4, 3/8, 1/8 | 5/4 |
| fcc O X U W | 1, 1/8, 1/8 | 5/4 |
| hcp triangle O, (½, 1/√12), (⅔, 0) | 1/3, 1/9 | 4/9 |

The triangle has its right angle at (½, 1/√12), and every triangle of the subdivision has one at the middle vertex of its path. For each fcc wedge this order and its reverse are the two of the 24 with orthogonal steps. Another order cuts the same wedge into other cells. In the order O L W K two of the 8 cells at m = 2 exceed 1/4. In the order O K L W all pass, but the squared longest edge grows from 5/4 to 19/8 (over m²). In the order O W K L neither happens, so right angles are sufficient, not necessary. A wedge given in another order would need its own test.

**Sharpness.** By the equality in (b) and (c) the bound is the maximum of S over the cell, so no smaller constant holds for S on these cells. That is a statement about S. It does not say that Lemmas 6 and 7 could not be proved with less at a given k.

**A cell where 1/4 fails.** For a regular tetrahedron with edge ℓ the weights ¼ give S = 6·ℓ²/16 = 3ℓ²/8. So 3/8 is right for a general tetrahedron, and right angles, or some other property of the cell, must be used to go below it.

## Where the loss enters

*Lemma 6 (helium).* There W(k) = Σt_iW(k_i) − S(k), and A and B do not depend on k. The test is W(k_i) ≥ L with any L ≥ S. A smaller L raises the lowest eigenvalue by the difference, exactly.

*Lemma 7 (argon).* The hypothesis is L ≥ S for every k of the cell, and α = β' + (1 + C₂/2)L with C₂ = 1.9124496. The lemma gives such an L. So the saving is multiplied by 1.956. As α stands also in A, B and c, the margin changes by about the saving, not exactly by it.

**The certificates on main stay valid as they are.** They use an L that is larger than needed, which makes the test harder to pass, never easier.

## What it would change

The loss in Ry, with C₂ included for argon; the meshes of the records are in bold. The formulas are exact, the decimals rounded.

| crystal | mesh | with 3/8 (hcp: 1/3) | with 1/4 |
|---|---|---|---|
| fcc He, a = 7.4 | m = 1 | 0.3379 | 0.2253 |
| | m = 2 | 0.0845 | 0.0563 |
| | **m = 5** | 0.0135 | 0.0090 |
| hcp He | (m, m_z) = (1, 1) | 0.2474 | 0.1940 |
| | (2, 1) | 0.0872 | 0.0738 |
| | **(5, 3)** | 0.0123 | 0.0102 |
| fcc Ar, a = 10.04 | m = 1 | 0.3591 | 0.2394 |
| | **m = 2** | 0.0898 | 0.0599 |
| | m = 3 | 0.0399 | 0.0266 |

On fcc the ratio is 2/3. On hcp the vertical part is unchanged, so the ratio lies between 2/3 and 1.

**Helium: no smaller mesh from the lemma (floats).** We ran the gap check of `check.py` on both certificates at coarser meshes, with its β and its constant unchanged. It passes at m = 2 for fcc, with 30 points in place of 168, and at (2, 1) for hcp, with 12 in place of 84. It fails at m = 1 and at (1, 1). Before the loss the lowest eigenvalue over the mesh is about 0.1344 for fcc and 0.1206 for hcp, the same on every mesh we tried. So with 1/4 these coarse meshes still fail: 0.2253 is above 0.1344, and on hcp the planar part alone, 0.1602, is above 0.1206 for every m_z. The smallest mesh is m = 2, or (2, 1), with either constant. The meshes on main are finer than needed for a reason that has nothing to do with the constant, and the mesh points are a small part of the time of the gap check. These runs were trials: they are not recorded, and the verdicts are for the β, sets and options of the certificates.

**Argon: no smaller mesh, more room (estimated).** Γ is a vertex, and the hypothesis of Lemma 7 there implies λ₅(H(0)) ≥ α. In floats λ₅(H(0)) = 0.7743 Ry. With β' = 0.642345, m = 1 needs 0.8817 with 1/4 and 1.0015 with 3/8. So m = 2, the mesh on main, is the smallest for this β' with either constant, if the float level is right. What changes is the room at a given mesh. [`GAP.md`](../experiments/gaproute_bands/GAP.md) observes that the largest β' that passes lies below λ₅(H(0)) by the loss plus about 0.022, a heuristic and not a theorem. With it, m = 2 would reach β' ≈ 0.69 in place of 0.662, and m = 3 about 0.725 in place of 0.71. We have not run this. The float trials of [`argon_float`](../experiments/argon_float/results.json) point the same way: in the cells at Γ, m = 2, the margin rises from 0.016 to 0.046 when its loss goes from 0.0898 to 0.0599.

**If a checker is changed.** It should test the hypothesis, not trust the order of the wedge: for each cell, in fractions, that the ball on the longest edge contains all vertices. That one test with (a) proves L = longest²/4, and it refuses the bad cells of the order O L W K.
