# Energy bounds without a gap, measured in floats

**Constant cells give two-sided bounds of width 9.7/L² Ry for silicon and 1.06/L² Ry for sodium on an L³ grid, with no gap. Windows of first-order
columns cut the loss at L = 8 to about 10⁻⁴ and 2·10⁻⁶ Ry.** Theorems, proofs, tables and costs: [`notes/no-gap-route.md`](../../notes/no-gap-route.md).

Reduced Hartree-Fock: no exchange, no correlation. Every number is a float; nothing here is an enclosure or a statement about a real material.
Energies in Ry per primitive cell without the ion-ion and G → 0 constants, lengths in bohr.

## Commands

| command | what | time |
|---|---|---|
| `sh experiments/nogap_float/run.sh si` (or `na`) | everything of the note at two cutoffs | an hour or more on the shared machine |
| `sh experiments/nogap_float/extra.sh` | frames with 6³ points per cell, and on L = 12 and 16, at the lower cutoff. After `run.sh` | similar |
| `uv run experiments/nogap_float/separation.py si 24 8 4` | the points where Lemma 4 gives a small c₀, with the best c₀ there | minutes |
| `uv run experiments/nogap_float/nogap.py constants NAME` | C₂ and the constants of the mesh | minutes |
| `python3 experiments/nogap_float/tables.py` | the tables of the note from `results/` | seconds |
| `uv run pytest tests/test_nogap_float.py` | the inequalities on small random matrices, and the program | about a minute |

`run.sh` starts one thread. `cache/` holds the self-consistent densities and is not committed.

## Files in `results/`

Names are `<command>-<crystal>-<cutoff in Ry>-<k-grid of the density>.json`, with `-q<Q>` if the points per cell were given.

- `constants-*`: C₂, ⟨S⟩L², S_maxL², ⟨|δ|²⟩L², Ω.
- `cells-*`: Theorems 1 and 2, one entry per L.
- `separation-*`: one entry per point with c₀ < 0.1 Ry by Lemma 4; the last number of the name is L.
- `fermi-*`: the loss of the lower end split by simplices that the Fermi surface meets.
- `frames-*`: windows and frames. `parts` has each label for all cells and for the Fermi cells.

## Inputs

- **Pseudopotentials:** GTH-PADE, from <https://raw.githubusercontent.com/pyscf/pyscf/master/pyscf/pbc/gto/pseudo/gth-pade.dat>, read 2 January 2027.
  Entries Si-q4, Na-q1, Al-q3, typed into `nogap.py`.
- **Lattices:** silicon a = 10.26 bohr (given with the task). Sodium, bcc, a = 4.2906 Å, as 429.06 pm in
  [WebElements](https://webelements.co.uk/sodium/crystal_structure.html) (read in a search result). Aluminium a = 4.0495 Å is from memory and was not used in any result.
- **Density:** self-consistent at a smearing of 0.005 Ry, for σ only. 8³ k-points for silicon, 16³ for sodium.
- **Shared code:** `experiments/gaproute_general/` and the older plane-wave programs, imported, not changed.

## Caveats

- **C₂ is a sampled maximum, not a bound.** The stored values were computed with a finer sampling (reach 7.5/r, 12 directions, 6 samples) than the
  present defaults of `nogap.py` (5.5/r, 6, 3). Running `constants` again overwrites them with the coarser sampling.
- ν in `frames` is fixed at the value of the finest grid in `cells`. The density error of the frames is not computed.
- The frames use the waves of the cell centre for the whole cell.
- `fermi` gives each corner an equal share of the loss, which is exact only in the mean over the mesh.

## Versions

Python 3.12.15, numpy 2.5.5, scipy 1.18.1, one thread. SHA-256 of the scripts and inputs: `SHA256SUMS` (from the top of the repository: `sha256sum -c experiments/nogap_float/SHA256SUMS`).
