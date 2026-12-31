# One explicit state in the four crystal programs

The sign of the hcp-fcc difference ([theorems](../../notes/theorems.md), Theorem 9) has a margin of 6.23 µRy per atom and combines bounds of different
programs, each in its own scaled units. Do they all bound the same functional (C)? Here one state is put into each of them, and every term is compared
with an evaluator written from the definition of (C) in the note, without code of the programs.

**Result: they agree.** The largest difference is 1.7e-11 Ry per atom, that is 1.7e-5 µRy. We looked for a wrong factor, sign, unit, volume, structure
factor or omitted constant and found none. This is a test in floating point, not a proof.

```
uv run python experiments/onestate/compare.py                 the table below, 30 s
uv run python experiments/onestate/compare.py real            the evaluator by a second route, 60 s
uv run python experiments/onestate/structure.py               one crystal described in two ways; the constant left out, 45 s
uv run python experiments/onestate/mutations.py               a wrong factor in the evaluator, 50 s
uv run python experiments/onestate/mutations.py missed        the largest error that is not noticed, 65 s
uv run python experiments/onestate/mutations.py programs      a wrong factor in a copy of the programs, 2 min, two processes
```

`tests/test_onestate.py` runs the comparison, four of the mutations and most of `structure.py`. It does not run the larger cells or the mutated copies.

## The state

On the 2×2×2 grid, plane waves up to 43.256 Ry (60 units in fcc, 30 in hcp), one band in fcc and two in hcp: a Gaussian times a polynomial with no
symmetry, `formula` in `evaluator.py`, made orthonormal and rounded to multiples of 2⁻²⁸. The programs and the evaluator get the same integers. The
state is averaged over the space group of the crystal, as the programs do; none of them takes a density without this symmetry. In `explicit` the same periodic
functions belong to the whole cell around a grid point, so its kinetic energy is larger by a known term, and its values are not those of the
other fcc or hcp program. σ is the density of each program's own certificate.

## The comparison

Ry per primitive cell; the difference is in Ry per **atom**. The evaluator is ours, the function is the one the certified run calls.

| crystal, program | bound in Theorem 9 | quantity | function | program | evaluator | difference |
|---|---|---|---|---|---|---|
| fcc `fcclower` | lower (T7b) | V_G + (8π/Ω)σ_G/\|G\|², worst of 126836 G | `Potential` | −0.000000020079 | −0.000000020079 | 2.0e-14 |
| | | ρ_G, worst of 3125 orbits | `density` | 1.351834306700 | 1.351834306700 | 4.4e-16 |
| | | 2⨍Tr[Hγ] | `residual`, `lower_end` | 1.060974634828 | 1.060974634828 | 2.7e-13 |
| | | −D(σ,σ)/2 | `lower_end` | −1.102384229845 | −1.102384229845 | 4.4e-16 |
| | | D(ρ−σ,ρ−σ)/2 | `lower_end` | 0.066121005826 | 0.066121005826 | 2.8e-17 |
| | | energy | `lower_end` | 0.024711410810 | 0.024711410810 | 2.7e-13 |
| fcc `explicit` | upper (T7c) | V_G + (8π/Ω)σ_G/\|G\|², worst of 45910 G | `Potential` | −0.000000020079 | −0.000000020079 | 2.0e-14 |
| | | ρ_G, worst of 1206 orbits | `one_orbit` | 1.351834306700 | 1.351834306700 | 4.4e-16 |
| | | 2⨍Tr[Hγ] | `one_orbit`, `combine` | 1.275002305141 | 1.275002305158 | 1.7e-11 |
| | | −D(σ,σ)/2 | `combine` | −1.102384229845 | −1.102384229845 | 2.2e-16 |
| | | D(ρ−σ,ρ−σ)/2 | `combine` | 0.066121005826 | 0.066121005826 | 5.6e-17 |
| | | energy | `combine` | 0.238739081122 | 0.238739081140 | 1.7e-11 |
| hcp `explicit` | upper (T8b) | V_G + (8π/Ω)σ_G/\|G\|², worst of 112322 G | `Potential` | −0.000000485146 | −0.000000485146 | 2.0e-14 |
| | | ρ_G, worst of 5412 orbits | `one_orbit` | −0.494640403385 | −0.494640403388 | 1.4e-12 |
| | | 2⨍Tr[Hγ] | `one_orbit`, `combine` | 2.591320674018 | 2.591320673999 | 9.7e-12 |
| | | −D(σ,σ)/2 | `combine` | −2.204835546926 | −2.204835546926 | 4.4e-16 |
| | | D(ρ−σ,ρ−σ)/2 | `combine` | 0.130429940806 | 0.130429940806 | 1.7e-14 |
| | | energy | `combine` | 0.516915067898 | 0.516915067878 | 9.7e-12 |
| hcp `rhfnband` | lower (T8a) | V_G + (8π/Ω)σ_G/\|G\|², worst of 112322 G | `Potential` | −0.000000485146 | −0.000000485146 | 2.0e-14 |
| | | ρ_G, worst of 5412 orbits | `density` | −2.684034221451 | −2.684034221451 | 1.3e-15 |
| | | 2⨍Tr[Hγ] | `density` | 2.279249139138 | 2.279249139138 | 2.0e-13 |
| | | the same | `products`, `ritz` | 2.279249139138 | 2.279249139138 | 2.0e-13 |
| | | −D(σ,σ)/2 | `self_energy` | −2.204835546926 | −2.204835546926 | 4.4e-16 |
| | | D(ρ−σ,ρ−σ)/2 | `distance` | 0.130429940806 | 0.130429940806 | 2.6e-16 |
| | | energy without D(ρ−σ,ρ−σ)/2 | `enclosure`, lower end | 0.074413592212 | 0.074413592212 | 2.0e-13 |
| | | energy | `enclosure`, upper end | 0.204843533017 | 0.204843533018 | 2.0e-13 |

What the bounds add on their safe side is no part of (C) and is taken off before the comparison: 9.3e-10 (`explicit`, fcc), 6.2e-9 (`explicit`, hcp) and
2.5e-6 (`rhfnband`) Ry per atom. In `fcclower` it is 36 Ry, because we put a placeholder where the run has the level from which it counts; so that
allowance is not tested here in any way. `lower_end` gets the Rayleigh quotients of our state where the run has lowest levels.

A first run of `explicit` in hcp was 2.3e-4 Ry per atom too high in D(ρ−σ,ρ−σ)/2. The reason was our state, not the program: its two columns were not
orthogonal. `explicit` leaves their overlap out of its density and bounds what that costs (`rest`). With orthonormal columns, as `explicit/make.py` writes
them, the difference is gone. The tolerance, 1e-9 Ry per atom, was not changed.

The evaluator by its second route, in real space (V from v(r) atom by atom, the Hartree energy from the autocorrelation of ρ): real space minus Fourier is 4.5e-11
and −2.2e-11 Ry per atom in fcc, 6.9e-11 and −3.1e-11 in hcp.

## One crystal described in two ways

**One function in two stackings.** fcc and hcp are the same layers in another order. A function whose waves do not notice a sideways shift of a layer sees the same
potential in both, so an fcc program and an hcp program must give it the same energy per atom. Such functions are input that each program takes unedited. Ry per atom:

| functions of the programs | fcc | hcp | difference |
|---|---|---|---|
| `fcclower` `residual`; `rhfnband` `products`, `ritz` | 2.806422973553 | 2.806422973553 | 4.7e-13 |
| `explicit` `grams` | 2.806422973553 | 2.806422973553 | 4.7e-13 |
| `explicit` `grams`, kinetic part | 3.679809558330 | 3.679809558330 | −4.4e-16 |
| evaluator, 2 Tr[Hγ] | 2.806422973553 | 2.806422973553 | −3.6e-15 |
| evaluator, whole energy | 2.555233706283 | 2.555233706283 | −3.6e-15 |

This compares units, axes and volumes of the programs directly with each other, without the evaluator. It says nothing about the waves that do see the
stacking (those only the table above tests), and nothing about the densities of the programs.

**One crystal in two cells.** The cell is a constant in every program, so this is a check of the evaluator alone: fcc with 2, 3 (hexagonal) and 4 (cubic) atoms and hcp with 4 and
6 atoms per cell give the energy per atom of the primitive cell to 6e-15 Ry.

## The constant left out at G = 0

It is −136.793344 µRy per atom in fcc and in hcp, by quadrature of v(r); the limit of the transform at a small G gives −136.807. That is 22 times the
margin. All four programs leave it out, and `fcchcp/decide.py` adds it nowhere, so it must cancel. It does: added to all four bounds, the two ends stay
at 6.230374 and 41.750602 (rounded floats). Added to the fcc bounds alone they would be −130.6 and −95.0, to the hcp bounds alone 143.0 and 178.5.

## Can the test fail?

A wrong factor in the evaluator is noticed in every program it concerns: 4π for 8π in the Hartree term, V in Ha, a factor 2 in its short-range part, the sign of C₂, a longer by 0.1 %, and in hcp
a minus sign for the second atom, the second atom straight above the first, or moved by c/1000. The smallest effect on an energy, that of the last one, is 1.4e-4 Ry per atom.

A wrong factor in a scratch copy of the programs (the copy without a change passes):

| change | noticed by |
|---|---|
| `rhfpsp/kpoint.py`, 4π for 8π | all rows of `fcclower` and of `explicit` in fcc except ρ_G; 0.73 Ry per atom in the energy |
| `rhfhcp/kpoint.py`, 4π for 8π | the same rows of `explicit` in hcp and `rhfnband`; 0.72 |
| `rhfpsp/kpoint.py`, V in Ha | potential, 2⨍Tr[Hγ] and energy in all four; 2.9 |
| `rhfhcp/kpoint.py`, volume of one atom | all rows of both hcp programs except ρ_G; 4.4 |
| `rhfhcp/kpoint.py`, second atom in another layer | the program itself refuses: the structure factor does not have the symmetry. The comparison never runs |
| `rhfnband/zone.py`, D(σ,σ) larger by 1e-8 | −D(σ,σ)/2 and the energies in the three runs that use it; 1.1e-8 |

**How large an error is missed?** We take a wrong constant of (C) in one program (8π, Z, C₁, C₂, r, all of V, or a) that shifts the numbers of this state by just under the tolerance, 1e-9 Ry per atom, a
relative error of 2e-10 to 2e-9. By first-order perturbation it would move the energy of the true ground state by at most 0.0017 µRy per atom. This is an estimate; the margin is 6.23. Without
reference to our state: the differences found in V_G + W_G inside the cutoff add up to at most 0.0043 µRy per atom for any density.

## Not covered

- V beyond the cutoff of each program, and the allowance τ for it. Our state has no waves there, and the products of its functions reach only 240 units of |G|² (120 in hcp).
- What turns a state or a grid into a bound: the strip inequality, the counts of levels, the allowance A_f, the remainders between grid points, `rest`, the rounding allowances. An error there does not change the functional and is not seen here.
- The first-order terms with which `explicit` varies its functions inside a cell: they are 0 in our state. `tests/test_explicit_check.py` tests them by quadrature in both crystals, with the potential of `explicit`.
- The runs behind the records: nothing here repeats them or reads their states.
- The ion-ion energy. It is not part of (C).
- That (C) is the right model of helium.
