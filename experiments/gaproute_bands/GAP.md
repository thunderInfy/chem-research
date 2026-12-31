# The gap check for argon, with verified arithmetic

The model everywhere in this file: fcc argon, reduced Hartree-Fock **without exchange and without correlation**, GTH-PADE-q8 pseudopotential,
a = 10.04 bohr, 4 occupied bands. H(k) = |G+k|² + w + V_nl(k), with w made from one fixed trial density, the one in the trial file of the energy
checker (`energy.py`, a separate program). Energies in Ry, k in units of u = 2π/a. The numbers say nothing about real argon.

**Proved by the program, under the assumptions below:** λ₅(H(k)) ≥ β' = 0.642345 Ry for every k. The last line of the run, word for word:

> PROVED: lambda_5(H(k)) >= 128469/200000 Ry (about 0.642345) for all k, H(k) = |G+k|^2 + w + V_nl(k), fcc argon, a = 10.04 bohr, reduced Hartree-Fock without exchange and correlation, GTH-PADE-q8, with w_0 = 0 and w the potential of the trial density 6255718a8672dd1b47197923a1e8a1f4972de3efdd4f37db66fbfbb1841542f8, exact, or rounded to 2^-56 and cut at |G|^2 <= 1126 (2 pi/a)^2 (GAP.md, (W)); smallest margin >= 0.02004 Ry

This is the statement that the energy checker assumes for argon, and hypothesis (H1ν) of the [general note](../../notes/gap-route-general.md) when
ν + β ≤ β'; the proof is Lemma 7 there. **Not proved here:** that λ₄ < β', where the lowest empty level is, that the crystal has a gap, and any
energy. In floats the highest occupied level is 0.510385 Ry and the lowest empty one 0.774305 Ry, at Γ, so in floats β' lies between them.

| file | what |
|---|---|
| `gap.py` | the program: tables, one cell, the verdict |
| `gap_model.py` | crystal, pseudopotential, the trial file, potential, projectors |
| `gap_lemma7.py` | Lemma 7 at one vertex, for any finite block |
| `gap_cells.py` | the cells, in exact fractions |
| `gap_floats.py` | float matrices with an error radius |
| `gap_sample.py` | λ₅ at random k in plain floats; proves nothing |
| `reading-gap.md` | a blind reading of the version before this one; its findings are [answered below](#the-reading-and-what-was-done) |
| `results/gap-m*.json` | records of the four runs of the table |
| `../../tests/test_gaproute_gap.py` | tests |

    uv run python experiments/gaproute_bands/gap.py TRIAL.xz --record OUT.json                 # m = 2
    uv run python experiments/gaproute_bands/gap.py TRIAL.xz --m 3 --record OUT.json           # m = 3
    uv run python experiments/gaproute_bands/gap.py TRIAL.xz --cells 0,8,16                    # some cells: proves nothing for the zone
    uv run python experiments/gaproute_bands/gap_sample.py TRIAL.xz 12 2
    uv run pytest -q tests/test_gaproute_gap.py

Every run computes all its cells; nothing is resumed, and no program reads a record. The last line is `PROVED`, `UNKNOWN` with the hypothesis
that failed and its number, or `PART` if some cells were not asked for. (`--cells` with all indices is a complete run, and may end with `PROVED`.)
A run that reaches a verdict ends with exit code 0 for `PROVED` and 1 for the other two. `--help` ends with 0 as well, and a crash has no verdict:
read the last line, not the exit code alone. The programs set the number of BLAS threads to 1 before numpy is loaded.

## Result

| mesh | β' | cells, points | (1 + C₂/2)L | smallest margin ≥ | smallest c ≥ | CPU | peak memory | verdict | record |
|---|---|---|---|---|---|---|---|---|---|
| m = 2 | 0.642345 | 24, 18 | 0.0898 | 0.02004 | 9.62 | 127 s | 0.59 GB | PROVED | `results/gap-m2-0.642345.json` |
| m = 2 | 0.662 | 24, 18 | 0.0898 | 0.00050 | 9.60 | 180 s | 0.54 GB | PROVED | `results/gap-m2-0.662.json` |
| m = 3 | 0.642345 | 81, 40 | 0.0399 | 0.06994 | 8.88 | 432 s | 0.56 GB | PROVED | `results/gap-m3-0.642345.json` |
| m = 3 | 0.71 | 81, 40 | 0.0399 | 0.00266 | 8.81 | 382 s | 0.56 GB | PROVED | `results/gap-m3-0.71.json` |

Trial density `6255718a8672dd1b47197923a1e8a1f4972de3efdd4f37db66fbfbb1841542f8` in all four. The margin of a vertex is a proved lower bound of the
lowest eigenvalue of the matrix W of Lemma 7; that of a cell is the smallest of its four. The program proposes 0.99 times a float eigenvalue
(rounded to binary32; 0 if that fails) and then proves the proposal, so margins sit 1% below the float eigenvalues by choice. The radii have not
been tabulated; that every proposal passed shows only that they are smaller than that 1%.

Before the repairs, with v from the density file instead of the trial file, the smallest margins were printed as 0.02005, 0.00050, 0.06995 and
0.00266. That file came from another run of the same float calculation. The coefficients of the two rounded potentials differ by at most 1.0e-8 Ry,
and the moduli of the differences add up to 7.3e-7 Ry, a bound for the norm. A last digit that is lower by one now comes mainly from the printing:
lower bounds are rounded down, before they were rounded to nearest.

**Larger β'.** A check that fails proves no upper limit for β' or λ₅; it says that this mesh and block do not suffice. At m = 2 the check passes at
0.662 and fails at 0.663 in the three cells at Γ. At m = 3 it passes at 0.71; at 0.712 those three cells were run alone and pass, which says
nothing about the zone; at 0.714 they fail. As a heuristic, against the float level 0.774305: at m = 2 the distance is 0.112, the loss of the mesh
0.090; at m = 3 it is 0.062 and 0.040. The remaining 0.022 would then be due to the block, η and c, but no theorem splits it so.

m = 2, β' = 0.642345, cell by cell (c and r of the worst vertex; margin and c rounded down, r up):

| cell | wedge | margin ≥ | c ≥ | r ≤ | \|J\| | \|J\|+\|I\| | vertices |
|---|---|---|---|---|---|---|---|
| 0 | OLKW | 0.02005 | 9.625 | 17.055 | 280 | 2164 | (0, 0, 0) (1/4, 1/4, 1/4) (3/8, 3/8, 0) (1/2, 1/4, 0) |
| 1 | OLKW | 0.15801 | 9.897 | 16.795 | 263 | 2177 | (1/4, 1/4, 1/4) (1/2, 1/2, 1/2) (5/8, 5/8, 1/4) (3/4, 1/2, 1/4) |
| 2 | OLKW | 0.15812 | 10.017 | 16.675 | 272 | 2183 | (1/4, 1/4, 1/4) (3/8, 3/8, 0) (5/8, 5/8, 1/4) (3/4, 1/2, 1/4) |
| 3 | OLKW | 0.15824 | 10.078 | 16.748 | 272 | 2180 | (1/4, 1/4, 1/4) (3/8, 3/8, 0) (1/2, 1/4, 0) (3/4, 1/2, 1/4) |
| 4 | OLKW | 0.21487 | 9.902 | 16.790 | 274 | 2178 | (3/8, 3/8, 0) (5/8, 5/8, 1/4) (3/4, 3/4, 0) (7/8, 5/8, 0) |
| 5 | OLKW | 0.21486 | 9.929 | 16.763 | 273 | 2179 | (3/8, 3/8, 0) (5/8, 5/8, 1/4) (3/4, 1/2, 1/4) (7/8, 5/8, 0) |
| 6 | OLKW | 0.21391 | 10.195 | 16.619 | 273 | 2185 | (3/8, 3/8, 0) (1/2, 1/4, 0) (3/4, 1/2, 1/4) (7/8, 5/8, 0) |
| 7 | OLKW | 0.22544 | 10.248 | 16.567 | 266 | 2190 | (1/2, 1/4, 0) (3/4, 1/2, 1/4) (7/8, 5/8, 0) (1, 1/2, 0) |
| 8 | OLUW | 0.02004 | 9.646 | 17.034 | 280 | 2165 | (0, 0, 0) (1/4, 1/4, 1/4) (1/2, 1/8, 1/8) (1/2, 1/4, 0) |
| 9 | OLUW | 0.15799 | 9.855 | 16.837 | 264 | 2175 | (1/4, 1/4, 1/4) (1/2, 1/2, 1/2) (3/4, 3/8, 3/8) (3/4, 1/2, 1/4) |
| 10 | OLUW | 0.15802 | 9.826 | 16.866 | 271 | 2174 | (1/4, 1/4, 1/4) (1/2, 1/8, 1/8) (3/4, 3/8, 3/8) (3/4, 1/2, 1/4) |
| 11 | OLUW | 0.15813 | 9.834 | 16.846 | 271 | 2175 | (1/4, 1/4, 1/4) (1/2, 1/8, 1/8) (1/2, 1/4, 0) (3/4, 1/2, 1/4) |
| 12 | OLUW | 0.20780 | 9.775 | 16.917 | 269 | 2172 | (1/2, 1/8, 1/8) (3/4, 3/8, 3/8) (1, 1/4, 1/4) (1, 3/8, 1/8) |
| 13 | OLUW | 0.20784 | 9.834 | 16.858 | 270 | 2175 | (1/2, 1/8, 1/8) (3/4, 3/8, 3/8) (3/4, 1/2, 1/4) (1, 3/8, 1/8) |
| 14 | OLUW | 0.20782 | 9.892 | 16.788 | 269 | 2178 | (1/2, 1/8, 1/8) (1/2, 1/4, 0) (3/4, 1/2, 1/4) (1, 3/8, 1/8) |
| 15 | OLUW | 0.22541 | 10.246 | 16.568 | 266 | 2190 | (1/2, 1/4, 0) (3/4, 1/2, 1/4) (1, 3/8, 1/8) (1, 1/2, 0) |
| 16 | OXUW | 0.02025 | 9.637 | 17.043 | 281 | 2165 | (0, 0, 0) (1/2, 0, 0) (1/2, 1/8, 1/8) (1/2, 1/4, 0) |
| 17 | OXUW | 0.16133 | 9.939 | 16.826 | 274 | 2177 | (1/2, 0, 0) (1, 0, 0) (1, 1/8, 1/8) (1, 1/4, 0) |
| 18 | OXUW | 0.17010 | 9.925 | 16.841 | 271 | 2175 | (1/2, 0, 0) (1/2, 1/8, 1/8) (1, 1/8, 1/8) (1, 1/4, 0) |
| 19 | OXUW | 0.17893 | 9.800 | 16.879 | 269 | 2173 | (1/2, 0, 0) (1/2, 1/8, 1/8) (1/2, 1/4, 0) (1, 1/4, 0) |
| 20 | OXUW | 0.18459 | 9.798 | 16.967 | 268 | 2170 | (1/2, 1/8, 1/8) (1, 1/8, 1/8) (1, 1/4, 1/4) (1, 3/8, 1/8) |
| 21 | OXUW | 0.18461 | 9.834 | 16.931 | 269 | 2172 | (1/2, 1/8, 1/8) (1, 1/8, 1/8) (1, 1/4, 0) (1, 3/8, 1/8) |
| 22 | OXUW | 0.19139 | 9.832 | 16.848 | 268 | 2175 | (1/2, 1/8, 1/8) (1/2, 1/4, 0) (1, 1/4, 0) (1, 3/8, 1/8) |
| 23 | OXUW | 0.20521 | 10.147 | 16.631 | 264 | 2187 | (1/2, 1/4, 0) (1, 1/4, 0) (1, 3/8, 1/8) (1, 1/2, 0) |

Settings: J holds the waves whose smallest kinetic energy over the four vertices is below 15 Ry, J and I together those below 62 Ry. The selection is
made in floats; any selection is allowed, and what was left out is bounded exactly. η = 0.03, C₂ = 1.9124496 (the program recomputes the bound of
Theorem 1 of the [projector note](../../notes/gap-route-projectors.md): 1.91244957), T from the vertex nearest to Γ. b = 34.5903 Ry.

## Which density, and which H

**The file.** The input is a trial file of the energy checker. This check uses `crystal` (must be `ar`), `nq` and `s`, and ignores the
other fields after seeing that they are there. `s` has one integer for each star of reciprocal vectors with 0 < |G|² ≤ nq u²; the stars are ordered by
|G|², then by their first member in the order of `core.lattice`. Here nq = 1126 (|G| ≤ 21 bohr⁻¹) and there are 1052 stars, 39 596 vectors.

**What s_G is.** s_G = integer · 2⁻⁵⁶ is the Fourier coefficient of the trial electron density in **electrons per primitive cell**:
ρ(x) = Ω⁻¹ Σ_G s_G e^{iGx}, Ω = a³/4, both spins counted. The coefficient at G = 0 would be the number of electrons, 8. It is **not in the file**
and is not used: the average of the potential is set to w₀ = 0, in both programs. That fixes the zero of energy, and β' means something only with it.

**The potential.** With h_G = 8π/(Ω|G|²) (Ry) and the local part V_G = (2/Ω) e^{−|G|²r²/2} (−4πZ/|G|² + (2π)^{3/2} r³ C₁), Z = 8, r = 0.4, C₁ = −7.1:

    w⁰_0 = 0,    w⁰_G = V_G + h_G s_G  for 0 < |G|² ≤ nq u²,    w⁰_G = V_G  for all larger G.

Matrix elements are ⟨G|w|G'⟩ = w_{G−G'}. The matrices of this check use v, which is w⁰ rounded to multiples of 2⁻⁴⁰ and cut at nq.

**The operators bounded.** The statement holds for H(k) = |G+k|² + w + V_nl(k), with the exact V_nl, for **every** w with

    w_0 = 0,    |w_G − w⁰_G| ≤ 2⁻⁵⁶  for 0 < |G|² ≤ nq u²,    w_G = w⁰_G or w_G = 0  for each larger G.                     (W)

*Proof.* The matrix w_{G−G'} is a convolution, so ‖w − v‖ ≤ Σ_G |w_G − v_G|. For |G|² ≤ nq u² a term is at most |w⁰_G − v_G| + 2⁻⁵⁶; beyond, v_G = 0 and
|w_G| ≤ |V_G|. So ‖w − v‖ ≤ τ with

    τ = Σ_{0<|G|²≤nq u²} |w⁰_G − v_G|  +  39 596 · 2⁻⁵⁶  +  Σ_{|G|²>nq u²} |V_G|  ≤  8.763e-9 Ry,

in balls, the last sum by `local_tail` (at most 8.34e-12 Ry). The check proves λ₅ ≥ β' + τ for H with v, and by Weyl's inequality λ₅ ≥ β' for H with w. ∎
The rounding of s to integers needs no error: the integers **are** the density.

**Its relation to the H of `energy.py`.** `energy.potential` rounds the same w⁰ to the nearest multiple of 2⁻⁵⁶ and cuts it at nq. It is a member of
(W), so the bound holds for the H from which that program computes its energy, with the exact V_nl, and also for the exact w⁰. What that program charges itself is not
charged here: its polynomial instead of V_nl (its number e, in β = β' − e − ν) and its own τ in the energy. A float comparison of the two potentials on
the density of the runs, all 39 596 coefficients in integers: the largest difference is 32 723 · 2⁻⁵⁶, half a unit of 2⁻⁴⁰ as it should be, and the
moduli add up to 8.7535e-9 Ry, below τ. The same test on a small density is `test_the_same_h_as_the_energy_checker`; pytest **skips it as
long as `energy.py` is not in this tree**. We ran the function by hand on the version 6c16993 of `energy.py`, and it passes.

**The digest** is the sha256 of nq and the integers of s, as little-endian int64, in this order; `energy.density_digest` is the same function, and the two programs
print the same string for the same density. **The two halves fit together only if the digests agree.** The sha256 of the file is printed for information: files with
other columns have another one. The file is read once; the bytes that are hashed are the bytes that are decoded. Types, shapes, the number of stars and the range
of the integers are tested before use, and pickles are refused. The density itself is not trusted and need not be: whatever the integers are, the
statement is about them.

**Where the density of the runs comes from.** `../argon_float/scf.py`, `run ar 21 21 8` (|G| ≤ 21 bohr⁻¹, 8³ k-points), the file `ar-21-21-8.npz` made for
the energy checker; the first member of each star, times 2⁵⁶, rounded. Our runs read a trial file with these integers and empty columns, sha256
`c901cedc5e40c6e403ae341ac1eb2ca6fa48f8616055f6fbe5617fa4dc412b0b`. The trial file with columns that `make_argon.py` of the energy checker made from the same density, sha256
`f940627a57450dce0c7d0d65557b9acdc06c03194c64c19e1b95d8a421940c3d`, has the **same digest**; cell 0 was run on it as well, with the same margin. No trial file is in the repository.

## Assumptions

- The statements of the notes: Lemmas 6' and 7, Theorem 1 with its program `../gaproute_projectors/bounds.py`, Lemma 1 there.
- (A1) to (A5) at the top of `gap_floats.py`: binary64 with rounding to nearest and gradual underflow; matrix products in numpy's BLAS computed from the K
  products and K − 1 additions, in any order, with or without fused operations (a BLAS with Strassen's method would break this); the accuracy of
  `math.fsum`; `math.nextafter`, exact conversion of floats to balls, comparisons of balls; numpy's integers inside int64. numpy's
  Cholesky and eigenvalue routines are not trusted.
- python-flint (Arb), and Python's integers and fractions.
- The bounds of the next section. The blind reading went through the 15 of the version before; what the repairs changed (5, 7, 12) has been read by nobody but us.
- That the program was run as it is: a record is a report of a run, not a proof that can be checked without running it again.

## Bounds in the code that are in no note

Each has its proof in the docstring named.

| # | bound | where |
|---|---|---|
| 1 | **One matrix instead of X.** If F − s·1_J > 0 for the whole block, then A ≥ a > 0 and W ≥ s | `gap_lemma7.py`, top |
| 2 | c may be replaced by a smaller c' > 0, since E ≥ 0 | `gap_lemma7.py`, top |
| 3 | E = (v²)_𝒫𝒫 − v_𝒫𝒫² with v² of the whole v, summed exactly in integers; so the tail of E is in it | `leak`; `squares` in `gap_model.py` |
| 4 | F ≥ shift − ‖F − shift − LLᵀ‖_F for any L (approximate Cholesky, rigorous residual) | `positive` in `gap_floats.py` |
| 5 | rounding errors of sums, products and norms, as one Frobenius radius per matrix; the inflation `up` and its uses, one by one | `gap_floats.py`, top; `up`, `gamma`, `norm`, `Mat` |
| 6 | b = Σ_G \|v_G\| ≥ ‖v‖ ≥ ‖v_QQ‖ for every Q | `potential` |
| 7 | τ ≥ ‖w − v‖ for every w of (W); β' + τ is checked (Weyl). τ ≤ 8.763e-9 Ry | `Potential`, `potential`, `Argon.cell` in `gap.py` |
| 8 | Σ\|V_G\| of the local part beyond a radius: at most 2(2√n+1)² vectors with \|m\|² = n, then a geometric series | `local_tail` |
| 9 | ‖(V₊)_QQ‖ for the infinite Q: the 5×5 Gram matrix of all rows minus that of the block's rows. No Gaussian tail is needed | `outer_norm`, `gram_of_all_rows` |
| 10 | V₋ = 0, because the Cholesky factor of h exists in balls | `root_of_h` |
| 11 | X_Q: exact minimum over the waves with \|m\| ≤ R left out, and (R − 5/4)² beyond | `Argon.block` in `gap.py` |
| 12 | one integer for each star, in the order of the file, with complete stars | `spread`, `potential` |
| 13 | the region x ≥ y ≥ z ≥ 0, x ≤ 1, x+y+z ≤ 3/2 has images that cover space | `gap_cells.py`, top, 1 |
| 14 | simplices cover a convex body if every facet inside it has a cell on both sides | `tiles` |
| 15 | Σt_i\|k_i − k\|² ≤ 3/8 of the largest squared edge | `gap_cells.py`, top, 3 |

Bound 1 replaces the X and ‖B − AX‖²/a of Lemma 7: it takes X = A⁻¹B, which exists once F > 0, and never computes it. Tests compare 3, 5, 7, 8
and 9 with direct sums, and 13 and 15 at random points.

## Checks

**λ₅ in floats at random k** (`gap_sample.py`: its own projectors and potential, but the cells and the reader of the trial file are those of the check; waves
below K = 12, 2 points in each of the 24 cells, uniform). The lowest λ₅ of the 48 points is 0.79656, at k = (0.098, 0.098, 0.014); the highest λ₄ is
0.51003. Near Γ:

| \|k\| | (1,0,0) | (1,1,0) | (1,1,1) |
|---|---|---|---|
| 0 | 0.774306 | 0.774306 | 0.774306 |
| 0.02 | 0.774804 | 0.774804 | 0.774804 |
| 0.05 | 0.777394 | 0.777390 | 0.777389 |
| 0.10 | 0.786309 | 0.786256 | 0.786234 |
| 0.20 | 0.817869 | 0.817331 | 0.816987 |

These are floats at some points: they suggest that the lowest empty level is at Γ, and prove nothing between the points.

**V_nl** agrees with direct quadrature of the radial functions of the table on 5 waves to 1e-11 Ry. The table was compared with CP2K's file on
31 December 2026 (source in `gap_model.py`). With the sign of the off-diagonal h of the s columns flipped **in the common table** (`bounds.py`), h stays
positive, but C₂ becomes 2.4715, above the 1.9124496 used, and the check refuses; a flip of one diagonal sign makes h indefinite, and it refuses too.

**Helium** (V_nl = 0, C₂ = 0) against the gap check of `../gaproute`, the lowest eigenvalue of W: fcc 0.04739659786 in both, hcp (n = 2)
0.029988366876 in both.

**Errors made on purpose.** On the four-wave family of the general note, whose level is known, a claim 10⁻⁴ too high is refused. It is accepted
if β' replaces α in c, in I or in J, if E or r is left out, or if the sign of h₋ is flipped; so the test sees each of these. A different T at
each vertex accepts a false claim for free waves; with one T it is refused. A missing, moved, doubled or flat cell is refused, and so is a
half-space without a normal.

**What the version before accepted.** We ran it once more. A planted state file with margins −1 gave `PROVED` for β' = 1000 without computing a cell. A
file replaced between the two reads gave the sha256 of one file and the potential of the other. An archive with a float32 density, or with entries of
other lengths, went through to the verdict (with mocked cells). Tests now forbid each of these.

## The reading, and what was done

The [reading](reading-gap.md) is of the version before this one, which took the density from `ar-21-21-8.npz` with sha256 `3fb728e1…`. Its author confirmed the bound
with an independent program, for the density of that file. That density is not the one used now: the two rounded potentials differ by up to
7.3e-7 Ry in norm (Result). So the independent confirmation is not about the digest above; that program should be run on it.

| finding | verdict there | answer |
|---|---|---|
| 1 one matrix | SOUND | unchanged |
| 2 smaller c | SOUND | unchanged |
| 3 leakage E | SOUND | unchanged |
| 4 residual test | SOUND | unchanged |
| 5 matrix radii | GAP; `up` WRONG in general | **Repaired.** The false general statement is gone. `up` now has a condition (*), a proof, and a list of all its uses with the reason why (*) holds. The arithmetic is assumed explicitly, (A1) to (A5). Sizes a user may choose are tested (`limits`, `Argon.block`, `Trial`) |
| 6 b | SOUND | unchanged |
| 7 τ | SOUND | **Extended** to the class (W), so that it covers the potential of the energy checker |
| 8 local tail | SOUND, loose by about 193 | unchanged: it is 8.34e-12 Ry at the present nq |
| 9 projector norm on Q | SOUND | unchanged |
| 10 h > 0 | SOUND | unchanged. That the test cannot see the sign of h₁₂ is right: the refusal in that case comes from C₂, see Checks |
| 11 X_Q | SOUND | unchanged; the squares are now tested to be below 2⁵³ |
| 12 stars | SOUND for the file given | **Replaced:** one integer for each star from the file, no representative is chosen any more |
| 13 zone | SOUND | unchanged |
| 14 tiling | SOUND; exclude 0·x + 0 ≥ 0 | **Repaired:** `tiles` refuses a half-space without a normal |
| 15 L | SOUND | unchanged |
| Lemma 7, cell 0 | SOUND | unchanged |
| state reuse | WRONG | **Repaired:** `--state` and all resuming are removed. The verdict uses only cells computed in the same process, wants each index once, and tests 0 < margin < ∞ itself |
| cell selection | SOUND; the docstring too broad | **Repaired:** the texts say "unless they are all of them" |
| density: two reads, hash of the file | WRONG | **Repaired:** one read; the verdict names the digest of the integers |
| density: raw array and symmetric density differ | WRONG | **Repaired:** the file holds one integer for each star, so there is no second density |
| density: no strict schema | WRONG | **Repaired:** fields, types, shapes, number of stars and ranges are tested; a malformed file gives `UNKNOWN` |
| GAP.md: spectral statements are floats | GAP | **Repaired** in the text: top, Larger β', Checks |
| GAP.md: rounding of printed numbers | GAP | **Repaired:** margin and c are rounded down, r up; the program says that all other decimals are to nearest. β' is printed as a fraction, the decimal with "about" |
| GAP.md: tested s, "negligible radii", "below 15 / 62" | GAP | **Repaired** in the text: Result, Settings |
| GAP.md: failures, 0.712, the split of 0.022 | GAP | **Repaired** in the text: Larger β'. The four full runs have records; the runs at 0.663, 0.712 and 0.714 were repeated but have none |
| GAP.md: sign flips | GAP | **Repaired** in the text: one diagonal sign; the change is in the common table |
| GAP.md: "no two runs give the same bytes" | GAP | **Removed**, with the section it was in |
| GAP.md: exit codes, crashes | GAP | **Repaired** in the text of GAP.md and of `--help` |
| GAP.md: number of threads | GAP | **Repaired:** set, not only defaulted, before numpy is loaded. If a caller has loaded numpy before, it has no effect; the proof does not need it |
| GAP.md: timings, memory, provenance cannot be authenticated | GAP | **Not repaired:** they are reports, and the proof does not use them |
| GAP.md: needs a fresh run | GAP | **Partly:** there is no other kind of run now. A record still does not replace one |
| independent zone check | SOUND | stands for the older file; not repeated for the density used now |

## Not done

- No reading of this version by another person or model, and no second program for the density used now.
- Block, η and T were taken from the float study and not tuned. The search for a larger β' changed β' only.
- `gap.py` does not prove that λ₄ < β'.
- The density of the energy checker for |G| ≤ 11 and other densities were not run with this version.
