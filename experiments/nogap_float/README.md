# Energy bounds without a gap, measured in floats

**Constant cells on an L³ grid give two-sided bounds with no gap, of width 11.19/L² Ry for silicon and 1.40/L² Ry for sodium by Theorem 1, and
9.67/L² and 1.06/L² with the lower end of Theorem 2 if its count n̄ equals N. In floats, windows of first-order columns cut the loss at L = 8 to
about 10⁻⁴ and 2·10⁻⁶ Ry.** The widths use the constants C₂ proved in [`../nogap_curvature/`](../nogap_curvature/README.md); the saved floats do not.
Theorems, proofs, tables and costs: [`notes/no-gap-route.md`](../../notes/no-gap-route.md).

Reduced Hartree-Fock: no exchange, no correlation. Every number is a float; nothing in `results/` is an enclosure, a bound of the
energy in the infinite basis, or a statement about a real material.
Energies in Ry per primitive cell without the ion-ion and G → 0 constants, lengths in bohr.

## Commands

| command | what | time |
|---|---|---|
| `sh experiments/nogap_float/run.sh si` (or `na`) | everything of the note at two cutoffs | an hour or more on the shared machine |
| `sh experiments/nogap_float/extra.sh` | frames with 6³ points per cell, and on L = 12 and 16, at the lower cutoff. After `run.sh` | similar |
| `uv run experiments/nogap_float/separation.py si 24 8 4` | the points where Lemma 4 gives a small c₀, with the best c₀ there | minutes |
| `uv run experiments/nogap_float/nogap.py constants NAME` | C₂ (sampled) and the constants of the mesh | minutes |
| `python3 experiments/nogap_float/tables.py` | the tables of the note from `results/`, except widths by formula, exponents and the cost table. Missing files are skipped without a message | seconds |
| `uv run pytest tests/test_nogap_float.py` | the inequalities on small random matrices, and the program | minutes |
| `uv run pytest tests/test_nogap_examples.py` | the examples and counterexamples of the note | minutes |

`run.sh` starts one thread. `cache/` holds the self-consistent densities and is not committed.

## Files in `results/`

Names are `<command>-<crystal>-<cutoff in Ry>-<k-grid of the density>.json`, with `-q<Q>` if the points per cell were given.

- `constants-*`: C₂, ⟨S⟩L², S_maxL², ⟨|δ|²⟩L², Ω.
- `cells-*`: Theorems 1 and 2, one entry per L.
- `separation-*`: one entry per orbit of points with c₀ < 0.1 Ry by Lemma 4; the last number of the name is L.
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

**The saved files are older than some corrections of the programs.** We did not run the crystals again. What a new run would change:

| what | saved | now | effect |
|---|---|---|---|
| ⟨\|δ\|²⟩ in `constants-*` | sampled, 7599/51200 (Si) and 2401/25600 (Na) of the squared edge | exact, 19/128 and 3/32 | "loss above" and "upper": +0.000474/L² Ry for Si, −0.000159/L² for Na |
| C₂ in `constants-*` | sampled, 2.0424493 and 1.3856280 | the same; the proved bounds are 2.04246 and 1.38603 | with the proved ones the three losses grow by less than 6·10⁻⁶ of themselves for Si and 1.2·10⁻⁴ for Na |
| linear excess in "upper" of `cells-*` | left out | added, and saved | at most 1.6·10⁻⁵ Ry for Si, 2·10⁻⁶ for Na (4N·10⁻⁶) |
| c₀ not positive by Lemma 4, in `separation-*` | replaced by the value on the complement, so such a point was dropped if that exceeded 0.1 | always listed | the one saved entry is a true value of Lemma 4; other points may be missing |
| the same in `frames-*` | replaced, without a mark | the same | "low" and "smallest c" may contain values that no lemma gives for the crystal |

Other limits:

- **The sampled C₂ is not a bound.** The stored values were computed with a finer sampling (reach 7.5/r, 12 directions, 6 samples) than the
  present defaults of `nogap.py` (5.5/r, 6, 3). Running `constants` again overwrites them with the coarser sampling.
- ν in `frames` and `fermi` is the value of the last grid saved in `cells`. It maximises the dual value of that grid, not the lower end of Theorem 2.
- `frames` compares 2Tr(H−ν)₋ at the same k-points. It does not impose the number of electrons, and the density error is not computed.
- "D up" uses frames with the count of occupied levels outside the Fermi cells; "D low" uses first-order windows there.
- First derivatives of the frames are central differences with step 10⁻³.
- The frames use the waves of the cell centre for the whole cell, and the sum over levels stops at m + 2.
- `fermi` gives each corner an equal share of the loss. That is exact for the sum over the mesh, not for one simplex or for the simplices at the
  Fermi surface. These are found by changes of the count at the sampled points, so a surface between the points is missed.
- Results are saved with ten digits.

## The attack

`attack.md` is the report of one blind attack on the note by another model (gpt-6.3-astra, effort xhigh, 2 January 2027), unchanged;
`attack.md.clean.json` is its manifest without the prompt and the owner's name and with local paths shortened. The reviewer saw the note before the
repairs. SHA-256 of the originals:

- report `efd85e9de2b5fda44b271c1fb919a3a7c2d0f57b9be6b7dc80c084fec61df9ee`
- manifest `1a7144fe3a645a83abdce7c619ed7190a7f230f5fdf95bc43dd609bf9888379a`

## Versions

Python 3.12.15, numpy 2.5.5, scipy 1.18.1, one thread. SHA-256 of the scripts and inputs: `SHA256SUMS` (from the top of the repository: `sha256sum -c experiments/nogap_float/SHA256SUMS`).
