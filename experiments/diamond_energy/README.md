# The energy half of diamond, joined with the gap half

The model is the electronic energy per primitive cell of diamond-structure carbon in the restricted Hartree-Fock functional **without exchange and
correlation**, with GTH-PADE pseudopotentials (q4), a = 3.566810 Å and all k of the Brillouin zone. **The number says nothing about real diamond.**

## Expectation, written before the rehearsal run

Settings: K = 23 bohr⁻¹ (15 665 waves), 110 columns, degrees 12-8-6, projectors of degree d = 8 on |G| ≤ 36 · 2π/a, β' = 2.2037, ν = 2.1175.

| term | from | expected, Ry per cell |
|---|---|---|
| residual, 2R/δ | R = 5.97e-8 (10 points per axis), δ = 0.0862 | 1.38e-6 |
| frame, 4 m̄ q | m̄ = 1.67, q = 7.7e-9 | 5.1e-8 |
| density, a²/2 | `../diamond_float/`, another trial file | about 1e-10 |
| projectors, 16 e | e = 1.7897e-9, proved | 2.86e-8 |
| potential, 16 τ | τ = 2.1506e-10, proved | 3.4e-9 |
| **width** | | **1.47e-6** |

R, q and m̄ are float estimates of `../diamond_float/README.md`, section 2. We take a width between 1.03 and 1.91 µRy (30 % either way) as agreement.

CPU time of one slice of each kind, with `timing.py` on the trial file of the rehearsal (one thread, machine in use by others):

| part | measured | whole run |
|---|---|---|
| potential, projectors, symmetry | 1.6 s | 1.6 s |
| inner products with the projectors | 53 s | 53 s |
| inner products of the columns | 30 s | 30 s |
| Chebyshev grid for M, 41 × 33 × 29 points on each of 3 wedges | 9.6 s for 957 points | 0.33 h |
| Gauss points, 40 × 27 × 23 on each of 3 wedges | 17.0 s for 621 points | 0.57 h |
| **energy half** | | **0.92 CPU h**, 1.4 GiB at the peak so far |

The gap half adds a few minutes. This is below the 3 CPU h at which we would have stopped.

The float energy of the same model to compare with is 9.77918 Ry (`../diamond_float/results.json`, 5³ Gauss points 9.779183169, 10³ mesh 9.779184183;
the values of the meshes 6³, 8³ and 10³ fall towards it). Those energies are at a finite cutoff, and a cutoff makes them too high.
