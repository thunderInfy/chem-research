# The gap check for argon, with verified arithmetic

The model everywhere in this file: fcc argon, reduced Hartree-Fock **without exchange and without correlation**, GTH-PADE-q8 pseudopotential,
a = 10.04 bohr, 4 occupied bands. H(k) = |G+k|² + v + V_nl(k), with v made from one fixed trial density. Energies in Ry, k in units of 2π/a.
The numbers say nothing about real argon.

**Proved by the program, under the assumptions below:** λ₅(H(k)) ≥ β' = 0.642345 Ry for every k of the zone. This is hypothesis (H1ν) of the
[general note](../../notes/gap-route-general.md), by its Lemma 7. The highest occupied level is 0.510385 Ry in floats, so β' lies in the gap; that
only four levels lie below β' is not part of this check. The check says nothing about the energy: that part is separate.

| file | what |
|---|---|
| `gap.py` | the program: tables, one cell, the verdict |
| `gap_model.py` | crystal, pseudopotential, density, potential, projectors |
| `gap_lemma7.py` | Lemma 7 at one vertex, for any finite block |
| `gap_cells.py` | the cells, in exact fractions |
| `gap_floats.py` | float matrices with an error radius |
| `gap_sample.py` | λ₅ at random k in plain floats; proves nothing |
| `../../tests/test_gaproute_gap.py` | tests |

    # the density scratch-argon/ar-21-21-8.npz: the `$S run ar` lines of ../argon_float/run.sh, up to ar 21 21 8
    uv run python experiments/gaproute_bands/gap.py --state FILE                      # m = 2: 141 CPU s
    uv run python experiments/gaproute_bands/gap.py --m 3 --state FILE                # m = 3: 412 CPU s
    uv run python experiments/gaproute_bands/gap_sample.py scratch-argon/ar-21-21-8.npz 12 2
    uv run pytest -q tests/test_gaproute_gap.py

The last line of `gap.py` is `PROVED`, `UNKNOWN` with the hypothesis that failed and its number, or `PART` if only some cells were asked for.
Only `PROVED` ends with exit code 0.

## Result

| mesh | β' | cells, points | (1 + C₂/2)L | smallest margin | smallest c | CPU | verdict |
|---|---|---|---|---|---|---|---|
| m = 2 | 0.642345 | 24, 18 | 0.0898 | 0.02005 | 9.63 | 141 s | PROVED |
| m = 2 | 0.662 | 24, 18 | 0.0898 | 0.00050 | 9.61 | 133 s | PROVED |
| m = 3 | 0.642345 | 81, 40 | 0.0399 | 0.06995 | 8.88 | 412 s | PROVED |
| m = 3 | 0.71 | 81, 40 | 0.0399 | 0.00266 | 8.82 | 427 s | PROVED |

One thread, peak memory 0.54 GB (m = 2) and 0.56 GB (m = 3). The margin of a vertex is a proved lower bound of the lowest eigenvalue of W; that
of a cell is the smallest of its four. The float study had 0.0202 (m = 2) and 0.0685 (m = 3, with another T). So the verified arithmetic costs nothing visible: margins are
0.99 times the float eigenvalue by choice, and the error radii are far below that.

**How far β' can be raised.** At m = 2 the check passes at 0.662 and fails at 0.663, in the three cells at Γ (lowest eigenvalue of W about −0.0005).
At m = 3 those three cells pass at 0.712 and fail at 0.714. The lowest empty level is 0.774305 in floats, at Γ. The distance at m = 2 is 0.112, of
which 0.090 is the loss of the mesh; at m = 3 it is 0.062, of which 0.040 is. The remaining 0.022 comes from the block, η and c.

m = 2, β' = 0.642345, cell by cell (c, r: the worst vertex):

| cell | wedge | margin | c | r | \|J\| | \|J\|+\|I\| | vertices |
|---|---|---|---|---|---|---|---|
| 0 | OLKW | 0.02005 | 9.626 | 17.054 | 280 | 2164 | (0, 0, 0) (1/4, 1/4, 1/4) (3/8, 3/8, 0) (1/2, 1/4, 0) |
| 1 | OLKW | 0.15802 | 9.897 | 16.795 | 263 | 2177 | (1/4, 1/4, 1/4) (1/2, 1/2, 1/2) (5/8, 5/8, 1/4) (3/4, 1/2, 1/4) |
| 2 | OLKW | 0.15813 | 10.017 | 16.675 | 272 | 2183 | (1/4, 1/4, 1/4) (3/8, 3/8, 0) (5/8, 5/8, 1/4) (3/4, 1/2, 1/4) |
| 3 | OLKW | 0.15824 | 10.079 | 16.748 | 272 | 2180 | (1/4, 1/4, 1/4) (3/8, 3/8, 0) (1/2, 1/4, 0) (3/4, 1/2, 1/4) |
| 4 | OLKW | 0.21487 | 9.903 | 16.790 | 274 | 2178 | (3/8, 3/8, 0) (5/8, 5/8, 1/4) (3/4, 3/4, 0) (7/8, 5/8, 0) |
| 5 | OLKW | 0.21486 | 9.929 | 16.763 | 273 | 2179 | (3/8, 3/8, 0) (5/8, 5/8, 1/4) (3/4, 1/2, 1/4) (7/8, 5/8, 0) |
| 6 | OLKW | 0.21392 | 10.196 | 16.619 | 273 | 2185 | (3/8, 3/8, 0) (1/2, 1/4, 0) (3/4, 1/2, 1/4) (7/8, 5/8, 0) |
| 7 | OLKW | 0.22544 | 10.248 | 16.566 | 266 | 2190 | (1/2, 1/4, 0) (3/4, 1/2, 1/4) (7/8, 5/8, 0) (1, 1/2, 0) |
| 8 | OLUW | 0.02005 | 9.646 | 17.033 | 280 | 2165 | (0, 0, 0) (1/4, 1/4, 1/4) (1/2, 1/8, 1/8) (1/2, 1/4, 0) |
| 9 | OLUW | 0.15799 | 9.856 | 16.836 | 264 | 2175 | (1/4, 1/4, 1/4) (1/2, 1/2, 1/2) (3/4, 3/8, 3/8) (3/4, 1/2, 1/4) |
| 10 | OLUW | 0.15803 | 9.826 | 16.866 | 271 | 2174 | (1/4, 1/4, 1/4) (1/2, 1/8, 1/8) (3/4, 3/8, 3/8) (3/4, 1/2, 1/4) |
| 11 | OLUW | 0.15814 | 9.835 | 16.845 | 271 | 2175 | (1/4, 1/4, 1/4) (1/2, 1/8, 1/8) (1/2, 1/4, 0) (3/4, 1/2, 1/4) |
| 12 | OLUW | 0.20780 | 9.776 | 16.916 | 269 | 2172 | (1/2, 1/8, 1/8) (3/4, 3/8, 3/8) (1, 1/4, 1/4) (1, 3/8, 1/8) |
| 13 | OLUW | 0.20785 | 9.835 | 16.858 | 270 | 2175 | (1/2, 1/8, 1/8) (3/4, 3/8, 3/8) (3/4, 1/2, 1/4) (1, 3/8, 1/8) |
| 14 | OLUW | 0.20783 | 9.893 | 16.787 | 269 | 2178 | (1/2, 1/8, 1/8) (1/2, 1/4, 0) (3/4, 1/2, 1/4) (1, 3/8, 1/8) |
| 15 | OLUW | 0.22542 | 10.247 | 16.568 | 266 | 2190 | (1/2, 1/4, 0) (3/4, 1/2, 1/4) (1, 3/8, 1/8) (1, 1/2, 0) |
| 16 | OXUW | 0.02025 | 9.638 | 17.042 | 281 | 2165 | (0, 0, 0) (1/2, 0, 0) (1/2, 1/8, 1/8) (1/2, 1/4, 0) |
| 17 | OXUW | 0.16133 | 9.940 | 16.826 | 274 | 2177 | (1/2, 0, 0) (1, 0, 0) (1, 1/8, 1/8) (1, 1/4, 0) |
| 18 | OXUW | 0.17011 | 9.925 | 16.840 | 271 | 2175 | (1/2, 0, 0) (1/2, 1/8, 1/8) (1, 1/8, 1/8) (1, 1/4, 0) |
| 19 | OXUW | 0.17894 | 9.801 | 16.879 | 269 | 2173 | (1/2, 0, 0) (1/2, 1/8, 1/8) (1/2, 1/4, 0) (1, 1/4, 0) |
| 20 | OXUW | 0.18459 | 9.799 | 16.967 | 268 | 2170 | (1/2, 1/8, 1/8) (1, 1/8, 1/8) (1, 1/4, 1/4) (1, 3/8, 1/8) |
| 21 | OXUW | 0.18461 | 9.835 | 16.931 | 269 | 2172 | (1/2, 1/8, 1/8) (1, 1/8, 1/8) (1, 1/4, 0) (1, 3/8, 1/8) |
| 22 | OXUW | 0.19140 | 9.832 | 16.847 | 268 | 2175 | (1/2, 1/8, 1/8) (1/2, 1/4, 0) (1, 1/4, 0) (1, 3/8, 1/8) |
| 23 | OXUW | 0.20521 | 10.148 | 16.630 | 264 | 2187 | (1/2, 1/4, 0) (1, 1/4, 0) (1, 3/8, 1/8) (1, 1/2, 0) |

Settings: J below 15 Ry, J and I together below 62 Ry, η = 0.03, C₂ = 1.9124496 (the program recomputes the bound of Theorem 1 of the
[projector note](../../notes/gap-route-projectors.md): 1.91244957), T from the vertex nearest to Γ. b = 34.5903 Ry.

## Which density

The run used `ar-21-21-8.npz` with sha256 `3fb728e1faa9f4abc21ab6e6ee00a6ebab3c52e02c6869ed1245236d3c5eff90`: |G| ≤ 21, 8³ k-points, made by
`../argon_float/scf.py`. **This is not the file named in the [float study](../argon_float/README.md)** (sha256 `640ed37b…`) but a rerun of the same
program, because that file is outside git. `scf.py` writes its CPU time into the file, so no two runs give the same bytes. Energy and levels
agree to all digits printed there. The statement is about the density of the file with the hash that the program prints. For the
other file run `gap.py --density FILE`; we have not. With the density for |G| ≤ 11 the check passes too, with the same smallest margin, 0.02005.

The density is untrusted. It is made exactly symmetric by a rule (`symmetric_density`), ρ₀ is set to 8, and v is rounded to multiples of 2⁻⁴⁰. The
largest change of a coefficient was 9e-16. v₀ = 0 fixes the zero of energy, so β' is meaningful only with that choice.

## Assumptions

- The statements of the notes: Lemmas 6' and 7, Theorem 1 with its program `../gaproute_projectors/bounds.py`, Lemma 1 there.
- binary64 with rounding to nearest, and matrix products in numpy's BLAS computed from the K products and K − 1 additions, in any order, with or
  without fused operations. A BLAS that uses Strassen's method would break this. NumPy's Cholesky and eigenvalue routines are not trusted.
- python-flint (Arb), and Python's integers and fractions.
- The bounds of the next section. Nobody but us has read them.

## Bounds in the code that are in no note

For a blind reader. Each has its proof in the docstring named.

| # | bound | where |
|---|---|---|
| 1 | **One matrix instead of X.** If F − s·1_J > 0 for the whole block, then A ≥ a > 0 and W ≥ s | `gap_lemma7.py`, top |
| 2 | c may be replaced by a smaller c' > 0, since E ≥ 0 | `gap_lemma7.py`, top |
| 3 | E = (v²)_𝒫𝒫 − v_𝒫𝒫² with v² of the whole v, summed exactly in integers; so the tail of E is in it | `leak`; `squares` in `gap_model.py` |
| 4 | F ≥ shift − ‖F − shift − LLᵀ‖_F for any L (approximate Cholesky, rigorous residual) | `positive` in `gap_floats.py` |
| 5 | rounding errors of sums, products and norms, as one Frobenius radius per matrix | `gap_floats.py`, top; `up`, `gamma`, `norm`, `Mat` |
| 6 | b = Σ_G \|v_G\| ≥ ‖v‖ ≥ ‖v_QQ‖ for every Q | `potential` |
| 7 | τ ≥ ‖exact v − v used‖: rounding of v and the local part beyond the density's sphere. β' + τ is checked (Weyl). τ = 8.9e-9 Ry | `potential`, `local_tail`, `Argon.cell` in `gap.py` |
| 8 | Σ\|V_G\| of the local part beyond a radius: at most 2(2√n+1)² vectors with \|m\|² = n, then a geometric series | `local_tail` |
| 9 | ‖(V₊)_QQ‖ for the infinite Q: the 5×5 Gram matrix of all rows minus that of the block's rows. No Gaussian tail is needed | `outer_norm`, `gram_of_all_rows` |
| 10 | V₋ = 0, because the Cholesky factor of h exists in balls | `root_of_h` |
| 11 | X_Q: exact minimum over the waves with \|m\| ≤ R left out, and (R − 5/4)² beyond | `Argon.block` in `gap.py` |
| 12 | the density made symmetric by an exact rule, with complete stars | `symmetric_density`, `potential` |
| 13 | the region x ≥ y ≥ z ≥ 0, x ≤ 1, x+y+z ≤ 3/2 has images that cover space | `gap_cells.py`, top, 1 |
| 14 | simplices cover a convex body if every facet inside it has a cell on both sides | `tiles` |
| 15 | Σt_i\|k_i − k\|² ≤ 3/8 of the largest squared edge | `gap_cells.py`, top, 3 |

Bound 1 replaces the X and ‖B − AX‖²/a of Lemma 7: it takes X = A⁻¹B, which exists once F > 0, and never computes it. Tests compare 3, 5, 7, 8
and 9 with direct sums, and 13 and 15 at random points.

## Checks

**λ₅ in floats at random k** (`gap_sample.py`, its own projectors and potential, waves below K = 12, 2 points in each of the 24 cells, uniform). The
lowest λ₅ of the 48 points is 0.79656, at k = (0.098, 0.098, 0.014); the highest λ₄ is 0.51003. All λ₅ are at least 0.154 above β'. Near Γ:

| \|k\| | (1,0,0) | (1,1,0) | (1,1,1) |
|---|---|---|---|
| 0 | 0.774306 | 0.774306 | 0.774306 |
| 0.02 | 0.774804 | 0.774804 | 0.774804 |
| 0.05 | 0.777394 | 0.777390 | 0.777389 |
| 0.10 | 0.786309 | 0.786256 | 0.786234 |
| 0.20 | 0.817869 | 0.817331 | 0.816987 |

So λ₅ is 0.132 above β' at Γ, its lowest value among these points.

**V_nl** agrees with direct quadrature of the radial functions of the table on 5 waves to 1e-11 Ry. The table was compared with CP2K's file on
31 December 2026 (source in `gap_model.py`). With the sign of the off-diagonal h of the s columns flipped, h stays positive, but C₂ becomes 2.4715,
above the 1.9124496 used, and the check refuses; the other sign flips make h indefinite.

**Helium** (V_nl = 0, C₂ = 0) against the gap check of `../gaproute`, the lowest eigenvalue of W: fcc 0.04739659786 in both, hcp (n = 2)
0.029988366876 in both.

**Errors made on purpose.** On the four-wave family of the general note, whose level is known, a claim 10⁻⁴ too high is refused. It is accepted
if β' replaces α in c, in I or in J, if E or r is left out, or if the sign of h₋ is flipped; so the test sees each of these. A different T at
each vertex accepts a false claim for free waves; with one T it is refused. A missing, moved, doubled or flat cell is refused.

## Not done

- No reading by another person or model, and no second program for the same cells.
- The two files of the density were not compared bit by bit.
- Block, η and T were taken from the float study and not tuned. The search for the largest β' changed β' only.
- `gap.py` does not prove that λ₄ < β'.
