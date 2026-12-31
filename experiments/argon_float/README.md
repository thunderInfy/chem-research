# Argon at its real cutoff, in floats

What a checker of the gap route ([`notes/gap-route-general.md`](../../notes/gap-route-general.md)) needs for fcc argon at the cutoff it will
use. The model is reduced Hartree-Fock: Hartree term and GTH-PADE pseudopotential, **no exchange, no correlation**; a = 10.04 bohr, 8
electrons, 4 bands, two s projectors and one p projector. **Every number computed here is a float. Nothing is an enclosure and nothing is
proved.** Two constants are quoted from a proof, [`notes/gap-route-projectors.md`](../../notes/gap-route-projectors.md): C₂ = 1.9124496 and 4ne ≤ 3.8e-10 Ry.
Energies in Ry per cell (one atom), |G| in 1/bohr.

## Answers

The estimate of the note survives, with one change: the degree on the first axis has to be 12, not 10, for a width of 0.02 µRy.

| | fine | coarse |
|---|---|---|
| sphere K of the columns, waves | 21, 39 597 | 19, 29 363 |
| columns r | 130 | 80 |
| degrees | 12-8-6 | 8-6-4 |
| R, all waves counted | 6.0e-10 | 6.9e-8 |
| width 4R/gap + 4·1.3·q + 4ne, with d = 9 and the proved 4ne ≤ 3.8e-10 Ry | 0.0100 µRy | 1.312 µRy |
| the same with d = 8 and the sampled e = 2.1e-10, which is no bound | 0.0129 µRy | 1.315 µRy |
| Lemma 7 | mesh m = 2, block 62 Ry (at most 2190 waves), η = 0.03 | the same |
| Gauss points, Chebyshev points at d = 9 | 87 360, 139 965 | 52 416, 87 885 |
| the same at d = 8 | 80 640, 117 711 | 44 352, 71 775 |
| CPU h at d = 9 (at d = 8) | 2.9 (2.6) | 0.9 (0.8) |
| memory (scaled) | 1.0 GB | 0.5 GB |

d is the Taylor degree of the projectors, e their error, n = 4. The checker will use d = 9 with the waves |G| ≤ 28, where the projector note proves
4ne ≤ 3.8e-10 Ry (Theorem 2). The value e = 2.1e-10 at d = 8 is a sample from the general note, on the sphere 23.6 and without the waves
beyond it; Lemma 4 of the projector note proves that this sphere is too small for 4ne < 1e-8. The factor 1.3 is m̄, an input of the general note's
cost estimate (`costs.json`); it was not computed again here. R and q do not depend on d.

### 1. Density and energy

Self-consistent with |G| ≤ K for the orbitals and |G| ≤ Q = 21 for the density. The density term is ½‖ρ − ρ'‖² in the Hartree norm.

| K | k-grid | energy | density term against K = 21, 8³ |
|---|---|---|---|
| 15 | 4³ | −6.146215151 | 4.9e-7 |
| 18 | 4³ | −6.146215364 | 4.9e-7 |
| 21 | 4³ | −6.146215364 | 4.9e-7 |
| 21 | 6³ | −6.146595285 | 7.7e-10 |
| 21 | 8³ | −6.146604890 | |
| 21 | 10³ | −6.146605272 | 2.6e-12 |
| 21 | 5³ Gauss points per wedge | −6.146603849 | 2.7e-11 |

At fixed 4³ the density terms are 1.1e-11 (K = 15 against 21) and 2.8e-14 (18 against 21). So the k-grid matters and K hardly does. For the
coarse target 4³ is enough (0.5 µRy against 2), for the fine one 6³ (0.0008 µRy against 0.02). The energy itself still moves by 0.4 µRy from 8³
to 10³; that is an error of the k-sum, which the checker does not use, as it integrates its trial state over the zone. K matters through R, below. The density beyond
|G| = 18 is worth 1.6e-11 Ry, beyond 21 8e-14.

The Gauss points are the worse zone integral here: they give the second shell of lattice harmonics with an error of 3e-5 and later shells up to
1e-2, where the 8³ grid is exact. For helium they give −1.4058088, 1.3e-5 Ry above the interval of T10, and 8³ lies inside it. We therefore compare with 8³.

*Checks.* At 60 Ry, 4³, `scf.py` gives −6.136918 and gap 0.2627. The program of the general note gives −6.137361 and 0.2626 (the note prints
the gap, 0.263, but no energy). The two differ by 4.4e-4 Ry in the energy and use different waves: `scf.py` takes the waves |G| ≤ K at
every k and the density up to |G| = 15, the other program |G+k|² ≤ 60 Ry and the density up to 240 Ry, |G| = 15.5. How much each of these does was not separated.
Helium (K = 30, Q = 37): −1.4057999 on 4³, −1.4058218323 on 6³,
−1.4058217867 on 8³, and −1.4058217875 on 8³ at K = 34. T10 has [−1.40582179996821, −1.40582178656702]; 4³ and 6³ fall outside it.

### 2. Gap

Top occupied 0.510385, lowest empty 0.774305, both at Γ: indirect gap **0.2639**, equal to the direct one. The 8³ and 6³ grids and the
meshes m = 2 (18 points) and m = 3 (40 points) all contain Γ and give the same values. On the 4³ density it is 0.2634, on 6³ 0.2639. The stop
value was 0.15.

### 3. The trial frame

Snapshots at 5 Lobatto points per axis of each wedge (213 distinct ones), columns by SVD, at the 8³ density. Singular values at K = 21:

| column | 20 | 40 | 60 | 80 | 100 | 120 | 140 | 160 | 200 | 240 |
|---|---|---|---|---|---|---|---|---|---|---|
| | 8.3e-3 | 2.7e-4 | 2.6e-5 | 4.8e-6 | 1.1e-6 | 2.3e-7 | 6.5e-8 | 1.9e-8 | 1.9e-9 | 2.8e-10 |

R in Ry², computed in one piece with the waves beyond K; "exact" means the best frame within the columns at each point (4 Gauss points
per axis), the other columns use 6.

| K | r | exact | 8-6-6 | 10-8-6 | 10-8-8 | 12-8-6 |
|---|---|---|---|---|---|---|
| 21 | 60 | 4.4e-7 | | | | |
| 21 | 80 | 3.1e-8 | | | | |
| 21 | 100 | 2.4e-9 | | | | |
| 21 | 110 | | 2.6e-8 | 2.1e-9 | 2.1e-9 | |
| 21 | 130 | 5.6e-10 | 2.6e-8 | 1.5e-9 | 1.5e-9 | 5.6e-10 |
| 21 | 160 | 4.6e-10 | 2.6e-8 | 1.5e-9 | 1.5e-9 | |
| 21 | 260 | 4.5e-10 | | | | |

| K | r | 6-6-4 | 8-6-4 |
|---|---|---|---|
| 18 | 70 | 1.9e-6 | 2.6e-7 |
| 18 | 80 | 1.8e-6 | 1.7e-7 |
| 18 | 100 | 1.7e-6 | 1.4e-7 |
| 19 | 70 | | 1.7e-7 |
| 19 | 80 | | 7.4e-8 |

- The floor from the waves beyond K is 4.5e-10 at K = 21, 1.2e-7 at K = 18 and about 2.4e-5 at K = 15.
- At 10-8-6 more columns do not help: the first axis limits R. The note's setting (r = 160, 10-8-6) has R = 1.5e-9, not 1.0e-9.
- The integral over the zone converges slowly for high degrees. At r = 130, 10-8-6: 1.54e-9 with 6 points per axis, 1.72e-9 with 8. At
  12-8-6: 5.6e-10 with 6, 6.0e-10 with 10. K = 19, r = 80: 7.4e-8 with 6, 6.9e-8 with 10. The first table uses 10.
- r is far below the stop value of 300.
- Density term of the frame's own density against the 8³ density, with 8 points per axis: 1.5e-11 Ry for both settings, below 0.0001 µRy.
- The energy of the fine frame, 2 tr(M − FM) over the zone minus the Hartree term, is −6.146605295 with 10 points per axis. That is 0.02 µRy below the
  10³ grid, by a different zone integral, so the two cannot be told apart at the accuracy of that grid.

### 4. Lemma 7

β' halfway in the gap, one T per cell (four columns on the waves below 15 Ry), J, coupling E, b and r as in the lemma.

| mesh | loss | cells | holds | smallest margin | largest block | smallest c | largest r of the lemma |
|---|---|---|---|---|---|---|---|
| m = 2 | 0.0898 | 24 | on all | **0.0202 Ry** | 2190 waves | 9.6 | 17.1 |
| m = 3 | 0.0399 | 81 | on all | 0.0685 Ry | 2168 waves | 8.9 | 17.9 |

- **The choice of T decides it.** With T from the centre of the cell, m = 2 fails at Γ (margin −0.025). Taken at the vertex nearest to Γ, it holds.
  The row m = 2 uses that vertex; m = 3 was run with T from the point 0.8 of the way from the centre to it.
- The −0.025, and the 0.030 below, are from scans of one cell with vertex Γ on the 6³ density; at the vertex the same scan gives 0.0202, as on 8³.
- The three cells that touch Γ have margins near 0.020; the others 0.16 to 0.23.
- The block is slightly above the 1000 to 2000 waves asked for. Smaller blocks failed in the cell at Γ
  for each η tried (0.03, 0.06, 0.12): β' plus the loss, b = 34.6 Ry and r must fit below the first wave left out. At 45 Ry c is −38, −13 and −1.1; at 50 Ry it is
  −22, −3.1 and +6.4, but there the margin is −0.035. A block of 80 Ry (3200 waves) with η = 0.01 gives 0.030 in the cell at Γ, with T at 0.8 of
  the way; the other cells were not run.
- The loss uses C₂ = 1.9124496, proved for all k, all directions and all vectors (Theorem 1 of the projector note). At m = 2 the
  margin of the cell at Γ falls about as fast as the loss grows: it is 0.0136, 0.0067 and −0.0002 for a constant of 2.2, 2.5 and 2.8 in place
  of C₂ (`one_cell` with another loss; these three are not in `results.json`).
- 156 CPU s for m = 2 and 506 for m = 3, in double precision.

### 5. Cost

Time per Gauss point on one thread, with the checker's own loops (`timing.py`; best of 3, d = 9, 5 columns per monomial):

| r | without projectors | projectors | factor |
|---|---|---|---|
| 46 | 9.7 ms | 8.1 ms | 1.84 |
| 80 | 22.4 ms | 12.7 ms | 1.57 |
| 130 | 52.3 ms | 19.7 ms | 1.38 |
| 160 | 76.4 ms | 23.2 ms | 1.30 |

The note assumed 2.5. `check.integrals` timed whole at r = 160 gives 74.3 ms, so the parts add up. The totals in the first table come from
`estimate.py`: these times, times the number of points; the gram stage from a timed chunk of 8192 waves; the rest scaled from helium. The note
had 4.8 CPU h and 1.2 GB for the fine setting, 1.2 CPU h and 0.6 GB for the coarse one.

## Recommendation

Build the checker, with K = 21, r = 130, degrees 12-8-6, mesh m = 2, a block of 62 Ry (2200 waves), T from the vertex nearest to Γ, η = 0.03 and the
density of the 8³ grid (`ar-21-21-8`). For a first run use the coarse setting: K = 19, r = 80, 8-6-4, the rest the same. Neither stop
value was met.

## Not done or not converged

- Snapshots at more than 5 points per axis were not tried. With 3 points R is 6 to 8 times larger at the same r (K = 19, r = 70 and 80).
- The times per point were measured at d = 9 and are used for both degrees; the d = 8 estimate is a little too high for that reason.
- Not timed: enclosures of the Taylor coefficients of the projectors, the bound of the 4×4 matrices between Chebyshev points, and Lemma 7
  with verified arithmetic. The inner products of the projector coefficients need 1.5 to 2 GB if held at once; they can be split. The memory
  above does not contain them.
- C₂ is proved, but the margins of Lemma 7 are floats.
- The machine was shared; CPU times can be off by some 10 %, more where memory bandwidth counts.
- The estimates of CPU h could be wrong by a factor of 2.

## Files

`scf.py` (density, levels), `frame.py` (columns, R, density of the frame), `lemma7.py`, `timing.py`, `estimate.py`; `results.json`, `timing.json`; the
test is `tests/test_argon_float.py`. They import `../gaproute_general/` and `../gaproute/`. `sh run.sh` lists every command behind the tables, in
order; all of it took about 1.5 to 2 CPU h.

Kept outside git, in `scratch-argon/` of the worktree:

| file | bytes | sha256 |
|---|---|---|
| `ar-21-21-8.npz` (density, levels) | 1 264 763 | `640ed37b943e53be61ac0e6cefbafd9fa284ddfd2ff0e481132c7e4fa73535e5` |
| `columns-ar-21-21-8-21-300-4.npz` (300 columns, K = 21) | 95 991 184 | `24e5385286d5aaf4b2d3decadd04b53c162e2e2ba53b0ef79b8c2c2593386f46` |
| `columns-ar-21-21-8-19-160-4.npz` (160 columns, K = 19) | 38 297 408 | `fdf517060e95a5559c736e651ad5eeb81dce784f163eee80d27b5da15f2ff7bb` |
| `ar-21-21-g5.npz` | 1 289 675 | `023ae531a5dbac38fd9d95af7d1bf1d74f928305e69955c8bfa51978d8bbbbc5` |

The orbitals at any k follow from the columns by a small eigenvalue problem (`Columns.frames`). A rerun gives the same numbers, but not the same
bytes.
