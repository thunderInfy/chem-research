# The gap check for argon, with verified arithmetic

The model everywhere in this file: fcc argon, reduced Hartree-Fock **without exchange and without correlation**, GTH-PADE-q8 pseudopotential,
a = 10.04 bohr, 4 occupied bands. H(k) = |G+k|² + w + V_nl(k), with w made from one fixed trial density, the one in the trial file of the energy
checker (`energy.py`, a separate program; `join.py` runs both). Energies in Ry, k in units of u = 2π/a. The numbers say nothing about real argon.

**Proved by the program, under the assumptions below:** λ₅(H(k)) ≥ β' = 0.642345 Ry for every k. The last line of the run, word for word:

> PROVED: lambda_5(H(k)) >= 128469/200000 Ry (about 0.642345) for all k, H(k) = |G+k|^2 + w + V_nl(k), fcc argon, a = 10.04 bohr, reduced Hartree-Fock without exchange and correlation, GTH-PADE-q8, with w_0 = 0 and w the potential of the trial density 6255718a8672dd1b47197923a1e8a1f4972de3efdd4f37db66fbfbb1841542f8, exact, or rounded to 2^-56 and cut at |G|^2 <= 1126 (2 pi/a)^2 (GAP.md, (W)); smallest margin >= 0.02004 Ry

This is the statement that `energy.py` alone assumes for argon and that `join.py` proves with the code of this check, and hypothesis (H1ν) of the [general note](../../notes/gap-route-general.md) when
ν + β ≤ β'; the proof is Lemma 7 there. **Not proved by `gap.py`:** that λ₄ < β', where the lowest empty level is, that the crystal has a gap, and any
energy. `join.py` also proves λ₄(H(k)) < β', from the trial functions of the energy checker, and so a gap above the fourth level. It prints this for two potentials of the class (W):
w = w⁰, the exact potential of the trial density, and w = v, the same one cut and rounded ([PROOFS.md, 8](PROOFS.md#8-the-join)). This does not establish the gap at a self-consistent minimizer. In a float calculation λ₄ = 0.510385 Ry and λ₅ = 0.774305 Ry at Γ, and β' lies between them. At the other points sampled λ₄ was lower and λ₅
higher; that is no proof that the extrema are at Γ.

| file | what |
|---|---|
| `gap.py` | the program: tables, one cell, the verdict |
| `gap_model.py` | crystal, pseudopotential, the trial file, potential, projectors |
| `gap_lemma7.py` | Lemma 7 at one vertex, for any finite block |
| `gap_cells.py` | the cells, in exact fractions |
| `gap_floats.py` | float matrices with an error radius |
| `gap_sample.py` | λ₅ at random k in plain floats; proves nothing |
| `reading-gap.md` | a blind reading of an older version; its findings are [answered below](#the-reading-and-what-was-done) |
| `reading-gap-2.md` | a second blind reading, of the version just before this one; [answered below](#the-second-reading-and-what-was-done) |
| `results/gap-m*.json` | records of the four runs of the table |
| `../../tests/test_gaproute_gap.py` | tests |

    uv run python experiments/gaproute_bands/gap.py TRIAL.xz --record OUT.json                 # m = 2
    uv run python experiments/gaproute_bands/gap.py TRIAL.xz --m 3 --record OUT.json           # m = 3
    uv run python experiments/gaproute_bands/gap.py TRIAL.xz --cells 0,8,16                    # some cells: proves nothing for the zone
    uv run python experiments/gaproute_bands/gap_sample.py TRIAL.xz 12 2
    uv run pytest -q tests/test_gaproute_gap.py

Every run computes all its cells; nothing is resumed, and no program reads a record. The last line is `PROVED`, `UNKNOWN` with the reason (a
hypothesis that was not verified, with its number where there is one, or a fault of the file), or `PART` if only some cells were asked for and all
of these passed; if one of them fails, the line is `UNKNOWN`. (`--cells` with all indices is a complete run, and may end with `PROVED`.)
A run that reaches a verdict ends with exit code 0 for `PROVED` and 1 for the other two. `--help` ends with 0 as well, and a crash has no verdict:
read the last line, not the exit code alone. `gap.py` asks for one BLAS thread, by environment variables set before it loads numpy; a library may
ignore them, and the proof does not need them. In `join.py` they come too late, since the energy checker has loaded numpy by then; set `OMP_NUM_THREADS=1` outside if one thread matters. Do not give the trial file as `--record`: the run is not affected, but the file is overwritten.

## Result

| mesh | β' | cells, points | (1 + C₂/2)L | smallest margin ≥ | smallest c ≥ | CPU | peak memory | verdict | record |
|---|---|---|---|---|---|---|---|---|---|
| m = 2 | 0.642345 | 24, 18 | 0.0898 | 0.02004 | 9.62 | 121 s | 0.56 GiB | PROVED | `results/gap-m2-0.642345.json` |
| m = 2 | 0.662 | 24, 18 | 0.0898 | 0.00050 | 9.60 | 122 s | 0.56 GiB | PROVED | `results/gap-m2-0.662.json` |
| m = 3 | 0.642345 | 81, 40 | 0.0399 | 0.06994 | 8.88 | 418 s | 0.58 GiB | PROVED | `results/gap-m3-0.642345.json` |
| m = 3 | 0.71 | 81, 40 | 0.0399 | 0.00266 | 8.81 | 416 s | 0.58 GiB | PROVED | `results/gap-m3-0.71.json` |

Trial density `6255718a8672dd1b47197923a1e8a1f4972de3efdd4f37db66fbfbb1841542f8` in all four. The margin of a vertex is a proved lower bound of the
lowest eigenvalue of the matrix W of Lemma 7; that of a cell is the smallest of its four. It is not the distance of λ₅ from β', nor a pivot. The
program guesses the lowest eigenvalue in floats, proposes 0.99 times the guess (rounded to binary32; 0 if that fails) and then proves the proposal, so
margins sit about 1% below the guesses by choice. A proposal that passed shows this about the radii: the last one, which bounds the residual of the
Cholesky test with all errors before it, was smaller than the shift of that test, at most 2⁻²⁰ and a thousandth of the guess. It says nothing about each
radius on the way, nor about the accuracy of the guess.

In the version that the first reading saw, with v from the density file instead of the trial file, the smallest margins were printed as 0.02005, 0.00050, 0.06995 and
0.00266. That file came from another run of the same float calculation. The coefficients of the two rounded potentials differ by at most 1.0e-8 Ry,
and the moduli of the differences add up to 7.3e-7 Ry, a bound for the norm. A last digit that is lower by one now comes mainly from the printing:
lower bounds are rounded down, before they were rounded to nearest.

The records were made again after the second reading, since the hash of the programs changed.
Compared with the records before, every number of every vertex and cell is the same; only times, memory, the hash of the file and that of the programs differ.

**Larger β'.** A check that fails proves no upper limit for β' or λ₅; it says that this run, with its mesh, block, T, η and shifts, did not prove
the claim. Another choice on the same mesh and block might. At m = 2 the check passes at
0.662 and fails at 0.663 in the three cells at Γ. At m = 3 it passes at 0.71; at 0.712 those three cells were run alone and pass, which says
nothing about the zone; at 0.714 they fail. As a heuristic, against the float level 0.774305 at Γ: at m = 2 the distance is 0.112, the loss of the mesh
0.090; at m = 3 it is 0.062 and 0.040. The remaining 0.022 would then be due to the block, η and c, but no theorem splits it so.

m = 2, β' = 0.642345, cell by cell. Margin and c are the smallest and r is the largest over the four vertices, each taken for itself: they need not belong to the same
vertex. In cell 0 the smallest margin is at Γ, but c is smallest and r largest at (1/2, 1/4, 0); the records have the numbers of each vertex. Margin and c are rounded
down, r up.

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

**The file.** The input is a trial file of the energy checker. This check uses `crystal` (must be `ar`), `nq` and `s`; of the
other seven fields it sees only that they are there and can be decoded. `s` has one integer for each star of reciprocal vectors with 0 < |G|² ≤ nq u²; the stars are ordered by
|G|², then by their first member in the order of `core.lattice`. Here nq = 1126 (|G| ≤ 21 bohr⁻¹) and there are 1052 stars, 39 596 vectors.

**What s_G is.** s_G = integer · 2⁻⁵⁶ is the Fourier coefficient of the trial electron density in **electrons per primitive cell**:
ρ(x) = Ω⁻¹ Σ_G s_G e^{iGx}, Ω = a³/4, both spins counted. The coefficient at G = 0 would be the number of electrons, 8. It is **not in the file**
and is not used: the average of the potential is set to w₀ = 0, in both programs. That fixes the zero of energy, and β' means something only with it.

**The potential.** With h_G = 8π/(Ω|G|²) (Ry) and the local part V_G = (2/Ω) e^{−|G|²r²/2} (−4πZ/|G|² + (2π)^{3/2} r³ C₁), Z = 8, r = 0.4, C₁ = −7.1:

    w⁰_0 = 0,    w⁰_G = V_G + h_G s_G  for 0 < |G|² ≤ nq u²,    w⁰_G = V_G  for all larger G.

Matrix elements are ⟨G|w|G'⟩ = w_{G−G'}. The matrices of this check use v, which is w⁰ rounded to multiples of 2⁻⁴⁰ and cut at nq.

**The operators bounded.** The statement holds for H(k) = |G+k|² + w + V_nl(k), with the exact V_nl, for **every** w with

    w_−G = conj(w_G)  for all G,    w_0 = 0,    |w_G − w⁰_G| ≤ 2⁻⁵⁶  for 0 < |G|² ≤ nq u²,    w_G = w⁰_G or w_G = 0  for each larger G.    (W)

The first condition says that w is a real function of x. It makes H(k) self-adjoint; without it "the fifth-lowest level" has no meaning. The symmetry of
the cube is not asked of w. The bound of the norm that follows does not use the first condition; Weyl's inequality does.

*Proof.* The matrix w_{G−G'} is a convolution, so ‖w − v‖ ≤ Σ_G |w_G − v_G|. For |G|² ≤ nq u² a term is at most |w⁰_G − v_G| + 2⁻⁵⁶; beyond, v_G = 0 and
|w_G| ≤ |V_G|. So ‖w − v‖ ≤ τ with

    τ = Σ_{0<|G|²≤nq u²} |w⁰_G − v_G|  +  39 596 · 2⁻⁵⁶  +  Σ_{|G|²>nq u²} |V_G|  ≤  8.763e-9 Ry,

in balls, the last sum by `local_tail` (at most 8.87e-12 Ry; the sum itself is about 4.60e-14). The program calls it with the largest |m|² that occurs, 1124; the shells 1125 and 1126 are empty. The check proves λ₅ ≥ β' + τ for H with v, and by Weyl's inequality λ₅ ≥ β' for H with w. ∎
The rounding of s to integers needs no error: the integers **are** the density.

**Its relation to the H of `energy.py`.** What follows was read in, and run with, the version 8898f4b of that program. The version now in this tree computes v in the same way. Its function
`energy.potential` cuts w⁰ at nq and rounds it to multiples of 2⁻⁵⁶. That this is a member of (W) rests on three things.

- *One value for each star.* It is computed for one member and copied to all, times a sign that is +1 for argon; `core.same_as_star` then compares each
  coefficient with those of its images under the symmetries. −1 is one of them, so w_−G = w_G, and both are real.
- *A good value before the rounding.* w⁰_G is a ball at 128 bits, and the integer nearest to its midpoint is taken. So the error is at most half a unit of 2⁻⁵⁶
  plus the radius, and (W) allows a whole unit. The radii of our own balls for V_G at 128 bits are below 10⁻²⁰ units. Rounding a poor approximation to the
  same grid would not be enough: w⁰ at (1,1,1) computed in binary32 is off by about 8e-9 Ry, some 10⁸ units. `energy.potential` adds the errors up in its own τ. Since
  the review of that program it also tests one by one that they are at most a unit, and refuses otherwise.
- *The finished table, for the density of the runs.* We compared all 39 596 coefficients with w⁰ in balls at 256 bits: the largest difference is 0.4995 units, and
  w_−G = w_G holds for all. This was done by hand, for this density and that version only. The record of the energy checker now has the largest difference as well, 0.49943 units, with balls at 128 bits.

So the bound holds for the H from which that program computes its energy, with the exact V_nl, and also for the exact w⁰. What that program charges itself is not
charged here: its polynomial instead of V_nl (its number e, in β = β' − e − ν) and its own τ in the energy. A comparison of the two rounded potentials on
the density of the runs, all 39 596 coefficients, in integers: the largest difference is 32 723 · 2⁻⁵⁶, just under half a unit of 2⁻⁴⁰ (32 768), and the
moduli add up to 8.7535e-9 Ry, below τ. The same test on a small density is `test_the_same_h_as_the_energy_checker`; it runs with the
version of `energy.py` in this tree. On 8898f4b we made its comparisons for the density of the runs (above).

**The digest** is the sha256 of nq and the integers of s, as little-endian int64, in this order; `energy.density_digest` is the same function, and the two programs
print the same string for the same density. **`join.py` accepts the two halves only if the densities are the same.** That is its rule and no mathematical necessity: a gap bound for another density would do as well, if the distance of the two
potentials were bounded by a proved number smaller than what the margins leave over. Nothing here computes such a number. Equal digests show this as well as sha256
identifies its input: that no two densities in use share a digest is an assumption, not a proof. So `join.py`, which runs
both halves, compares nq and the integers themselves ([PROOFS.md, 8](PROOFS.md#8-the-join)). The sha256 of the file is printed for information; it depends on the columns too, which this check does not use.

**What is tested in the file.** It is read once; the bytes that are hashed are the bytes that are decoded. It has to be an archive that can be decoded, without
pickles, without two entries of one name, and with the ten names of a trial file of argon, no more and no fewer. `crystal` has to be the text `ar`; `nq` one int64 with
0 < nq < 8000; `s` bytes in eight rows and at least one column, whose integers are below 2⁶² in modulus and as many as there are stars. If one of these fails, the
answer is `UNKNOWN`. **The other seven fields** (`nk`, `columns`, `shift`, `u`, `c0`, `c1`, `c2`) are not tested further: with a wrong value or shape there the file is no
trial file for the energy checker, but the density and the statement about it are the same. A file too large for the memory may end in a crash, which has no verdict. The byte
planes of `s` are put together in the order of the machine, so the reader refuses a big-endian machine. The density itself is not trusted and need not
be: whatever the integers are, the statement is about them.

**Where the density of the runs comes from.** `../argon_float/scf.py`, `run ar 21 21 8` (|G| ≤ 21 bohr⁻¹, 8³ k-points), the file `ar-21-21-8.npz` made for
the energy checker; the first member of each star, times 2⁵⁶, rounded. Our four runs read the trial file that `make_argon.py` of the energy checker made from this
density, sha256 `f940627a57450dce0c7d0d65557b9acdc06c03194c64c19e1b95d8a421940c3d`, which is also the file of the second reading. The runs before it read a file with
the same integers and empty columns, sha256 `c901cedc5e40c6e403ae341ac1eb2ca6fa48f8616055f6fbe5617fa4dc412b0b`, with the **same digest**. No trial file is in the repository.

## Assumptions

- The statements of the notes: Lemmas 6' and 7, Theorem 1 with its program `../gaproute_projectors/bounds.py`, Lemma 1 there.
- (A1) to (A5) at the top of `gap_floats.py`: binary64 with rounding to nearest and gradual underflow; matrix products in numpy's BLAS computed from the K
  products and K − 1 additions, in any order, with or without fused operations (a BLAS with Strassen's method would break this); the accuracy of
  `math.fsum`; `math.nextafter`, exact conversion of floats to balls, comparisons of balls; numpy's integers inside int64. numpy's
  Cholesky and eigenvalue routines are not trusted.
- python-flint (Arb), and Python's integers and fractions.
- The bounds of the next section. The second blind reading went through all 15 as they stand in the code; no formula was changed after it. The condition w_−G = conj(w_G)
  in 7, which it asked for, and the other changes of text came after it. The two [readings of the join](README.md#who-has-read-the-join) had this file before them, but did not go through the 15 bounds again.
- That the program was run as it is: a record is a report of a run, not a proof that can be checked without running it again. Its hash of the programs is that of the
  source files as they were on the disk when the run began, no evidence of the code that was executed.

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
| 10 | V₋ = 0, because every pivot of the Cholesky factorization of h is proved positive. If one is not, nothing follows about V₋, and the check refuses | `root_of_h` |
| 11 | X_Q: exact minimum over the waves with \|m\| ≤ R left out, and (R − 5/4)² beyond | `Argon.block` in `gap.py` |
| 12 | one integer for each star, in the order of the file, with complete stars | `spread`, `potential` |
| 13 | the region x ≥ y ≥ z ≥ 0, x ≤ 1, x+y+z ≤ 3/2 has images that cover space | `gap_cells.py`, top, 1 |
| 14 | simplices cover a convex body if every facet inside it has a cell on both sides | `tiles` |
| 15 | Σt_i\|k_i − k\|² ≤ 3/8 of the largest squared edge | `gap_cells.py`, top, 3 |

Bound 1 replaces the X and ‖B − AX‖²/a of Lemma 7: it takes X = A⁻¹B, which exists once F > 0, and never computes it. Tests compare 3, 5, 7, 8
and 9 with direct sums, and 13 and 15 at random points.

## Checks

**λ₅ in floats at random k** (`gap_sample.py`: its own projectors and potential, but the cells and the reader of the trial file are those of the check; waves
below K = 12, 2 points in each of the 24 cells, uniform). The lowest λ₅ found at the 48 points is 0.79656, at k = (0.098, 0.098, 0.014); the highest λ₄ found is
0.51003. These are no extrema over the zone. Near Γ:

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
each vertex accepts a false claim for free waves; with one T it is refused. In the tests made, a missing, a moved, a doubled and a flat cell are refused, and
so is a half-space without a normal. That a doubled cell is refused is no general rule: at m = 1, where a wedge is one cell, that cell twice passes. It leaves no hole, and
covering is all that is needed.

**What the version before accepted.** We ran it once more. A planted state file with margins −1 gave `PROVED` for β' = 1000 without computing a cell. A
file replaced between the two reads gave the sha256 of one file and the potential of the other. An archive with a float32 density, or with entries of
other lengths, went through to the verdict (with mocked cells). Tests now forbid each of these.

## The reading, and what was done

The [first reading](reading-gap.md) is of an older version, which took the density from `ar-21-21-8.npz` with sha256 `3fb728e1…`. Its author confirmed the bound
with an independent program, for the density of that file. That density is not the one used now: the two rounded potentials differ by up to
7.3e-7 Ry in norm (Result). So that confirmation is not about the digest above; the one of the [second reading](#the-second-reading-and-what-was-done) is.
The answers in this table are those given then, with the corrections of the second reading.

| finding | verdict there | answer |
|---|---|---|
| 1 one matrix | SOUND | unchanged |
| 2 smaller c | SOUND | unchanged |
| 3 leakage E | SOUND | unchanged |
| 4 residual test | SOUND | unchanged |
| 5 matrix radii | GAP; `up` WRONG in general | **Repaired.** The false general statement is gone. `up` now has a condition (*), a proof, and a list of all its uses with the reason why (*) holds. The arithmetic is assumed explicitly, (A1) to (A5). Sizes a user may choose are tested (`limits`, `Argon.block`, `Trial`) |
| 6 b | SOUND | unchanged |
| 7 τ | SOUND | **Extended** to the class (W), so that it covers the potential of the energy checker |
| 8 local tail | SOUND, loose by about 193 | unchanged: the program charges at most 8.87e-12 Ry at the present nq |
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
| density: no strict schema | WRONG | **Repaired:** fields, types, shapes, number of stars and ranges are tested for what the proof uses; see "What is tested in the file" |
| GAP.md: spectral statements are floats | GAP | **Repaired** in the text: top, Larger β', Checks |
| GAP.md: rounding of printed numbers | GAP | **Repaired:** margin and c are rounded down, r up; all other decimals are approximate. β' is printed as a fraction, which is what is proved; the decimal has "about", since it is rounded from a converted float and need not be the decimal nearest to the fraction |
| GAP.md: tested s, "negligible radii", "below 15 / 62" | GAP | **Repaired** in the text: Result, Settings |
| GAP.md: failures, 0.712, the split of 0.022 | GAP | **Repaired** in the text: Larger β'. The four full runs have records; the runs at 0.663, 0.712 and 0.714 were repeated but have none |
| GAP.md: sign flips | GAP | **Repaired** in the text: one diagonal sign; the change is in the common table |
| GAP.md: "no two runs give the same bytes" | GAP | **Removed**, with the section it was in |
| GAP.md: exit codes, crashes | GAP | **Repaired** in the text of GAP.md and of `--help` |
| GAP.md: number of threads | GAP | **Repaired:** one thread is asked for, not only by default, before numpy is loaded. That does not force every library, and has no effect if a caller has loaded numpy before; the proof does not need it |
| GAP.md: timings, memory, provenance cannot be authenticated | GAP | **Not repaired:** they are reports, and the proof does not use them |
| GAP.md: needs a fresh run | GAP | **Partly:** there is no other kind of run now. A record still does not replace one |
| independent zone check | SOUND | stands for the older file. For the density used now see the second reading, whose program confirms β' on all 24 cells |

## The second reading, and what was done

The [second reading](reading-gap-2.md) is of the version just before this one, by a model of another family in a clean room, and about the density of the digest above. The
packages were missing there, so it could not run our driver; it ran a program of its own. We checked each finding ourselves. All of them are right.
The code was changed in one place, the refusal of big-endian machines; the rest is text.

| finding | verdict there | answer |
|---|---|---|
| density and model | SOUND | unchanged |
| strict reader | WRONG: columns may be nonsense; the byte order is the machine's | **Repaired:** the text says what is tested, and that seven fields are not. A big-endian machine is refused, with a test |
| digest as identification | GAP: equal digests are no proof | **Repaired** in the text: an assumption; `join.py` compares the integers |
| 1 to 6 | SOUND | unchanged |
| 7 τ and (W) | GAP: w need not be Hermitian | **Repaired:** w_−G = conj(w_G) is in (W), here and in the docstrings. What the membership of `energy.potential` rests on is said above, and its table was compared with w⁰ |
| 8 local tail | SOUND; the number stated is not that of the call | **Repaired:** 8.87e-12 for 8.34e-12, which belongs to 1126 instead of 1124. τ ≤ 8.763e-9 had the right one in it |
| 9 | SOUND | unchanged |
| 10 h > 0 | SOUND; the text of the refusal says too much | **Repaired:** "h > 0 is not proved" |
| 11 to 13, 15 | SOUND | unchanged |
| 14 tiling | SOUND; one cell doubled at m = 1 passes | **Repaired** in the text: Errors made on purpose. We ran the case, and it passes |
| Lemmas 6' and 7 in the driver | SOUND | unchanged |
| the verdict of the command line | SOUND | unchanged. The function `verdict` called with invented rows believes them; only the program that calls it knows where they come from |
| GAP.md: "c and r of the worst vertex" | WRONG | **Repaired:** each is the extremum over the four vertices |
| GAP.md: proposals and radii; "do not suffice" | GAP | **Repaired:** what a proposal that passed shows, and what a failure means |
| GAP.md: rounding, GB, threads | SOUND with restrictions | **Repaired:** the fraction is what is proved; GiB; one thread is asked for, not forced |
| GAP.md: `UNKNOWN` with a number, `PART` | GAP | **Repaired** here and in `--help` |
| GAP.md: sampled levels are no extrema | GAP | **Repaired:** top, Larger β', Checks |
| GAP.md: hash of the programs; hash of files with other columns | GAP | **Repaired** in the text: Assumptions, The digest |
| GAP.md: runs, timings, origin of the density, tests, history cannot be authenticated | GAP | **Not repaired:** they are our reports, and the proof does not use them |
| independent check on this file | SOUND: λ₅ ≥ 0.643117202 Ry on all 24 cells | stands for the density of the records |

**The program of the reader** is at the end of the reading. We ran it on the same trial file, and the smallest pivot of each of the 24 cells agrees with the reader's
table, rounded down to three places as there. This is a repetition by us, not one more check. The program takes nothing from our code, but it rests on the same paper: Theorem 1 with its C₂ and Lemma 1
of the projector note, Lemmas 6' and 7 of the general note, and the three wedges with their 24 cells. An error there would be in both. For the three wedges this is now excluded by other means: [`wedges.py`](../gaproute/wedges.py) certifies in exact arithmetic that
they and their images fill the zone ([`tests/test_gaproute_wedges.py`](../../tests/test_gaproute_wedges.py) runs it for argon). It says nothing about the 24 cells. The reader's own are the reading of the file, the
matrices, the splitting into blocks, the inequality for the projectors outside the block and the bounds of rounding, which are for ordinary binary64 arithmetic and are proved in the reading, not computed.

## Not done

- No person outside the team has read any of this. The changes made after the second reading have been read by nobody but us.
- The second reader could not run `gap.py`; the four runs are ours alone.
- `join.py` runs this check and the energy checker on one file and compares what they used. A model of another family has read it twice, [first](reading-join.md) and, after the repairs, [again](reading-join-2.md). The second reading had the repaired texts, programs
  and tests and the record of the coarse run; it ran none of our programs. The record of the fine run, its texts, and [what was changed after the second reading](answer-join-2.md) have been read by nobody outside the team. `join.py` was run on the coarse and on the fine trial data, which have the same density.
- Block, η and T were taken from the float study and not tuned. The search for a larger β' changed β' only.
- `gap.py` does not prove that λ₄ < β'; `join.py` does.
- The density of the energy checker for |G| ≤ 11 and other densities were not run with this version.
