# Diamond by the gap route, measured in floats

**Recommendation: go.** At a cutoff of 23 bohr⁻¹ an interval of about 1.46 µRy per cell should take about 1.5 CPU h, and at 24 bohr⁻¹ one of about
0.0929 µRy per cell about 3.1 CPU h, with about 3 GB (all estimated from floats). The note said 13 CPU h and 0.10 µRy per atom. The second run
costs so little more that it can be the one to make, with the smaller as a rehearsal. The indirect gap is 0.1727 Ry (float), not 0.184, and Lemma 7
holds in floats on 75 mesh points.

**The largest uncertainty is not the machine time.** It is the part of the checker that does not exist yet: two atoms give v and the projectors signs
under half of the symmetry operations, and the statement about symmetry in `energy.py` is proved for one atom at the origin (section 5). Nothing
here tests that. In the numbers, the largest is the cost rule, which was 1.27 and 1.62 times too high for argon; then R, which still grows by 10 %
from 8 to 10 Gauss points per axis. The margin of Lemma 7 at the recommended mesh is 0.0125 Ry (float), small against the gap; what verified rounding takes from it was not measured.

Reduced Hartree-Fock (no exchange, no correlation), GTH-PADE carbon q4, a = 3.566810 Å. Every number on this page is a float or an estimate.
Nothing here is an enclosure, and nothing is a statement about real diamond. Energies in Ry per cell of two atoms, lengths in bohr.
Commands: `run.sh`; numbers: `results.json` and `timing.json`; test: `tests/test_diamond_float.py`.

## 1. Density, levels and the gap

| run (K, cut of v, k-grid) | energy (float) | highest level 4 | lowest level 5 | gap on that grid |
|---|---|---|---|---|
| 20, 24, 6³ | 9.780515310 | 2.117914 | 2.302326 | 0.184412 |
| 24, 24, 6³ | 9.780515306 | 2.117914 | 2.302326 | 0.184412 |
| 28, 24, 6³ | 9.780515306 | 2.117914 | 2.302326 | 0.184412 |
| 24, 24, 8³ | 9.779314505 | 2.117474 | 2.292417 | 0.174943 |
| 24, 24, 10³ | 9.779184183 | 2.117409 | 2.290163 | 0.172754 |
| 24, 24, 5³ Gauss points per tetrahedron | 9.779183169 | (no Γ) | (no Γ) | |

**Indirect gap 0.1727 (float).** The valence top is at Γ, 2.117400, three-fold. The conduction bottom is at 0.8127 of the line from Γ to X,
2.290063; a search without the constraint to the line stays on it. The direct gap is 0.3489, the lowest level 0.4552.

- **Cutoff:** K from 20 to 24 changes the energy by 4·10⁻⁹ and the gap by 5·10⁻⁸; from 24 to 28 by 7·10⁻¹² and 4·10⁻⁸. 0.5‖Δρ‖²_h between
  20 and 24 is 5·10⁻¹⁴.
- **k-grid:** 6³ → 8³ → 10³ changes the energy by −1.2·10⁻³ and −1.3·10⁻⁴; 10³ and 5³ Gauss points differ by 1.0·10⁻⁶, but that is a
  coincidence: the exact frames of section 2 give 9.779183 with 5 and 9.779165 with 8 and 10 Gauss points per axis and the same density. So the
  energies of the table are too high by about 2·10⁻⁵, and the converged one is near 9.779165 (float). The density itself is better converged:
  0.5‖Δρ‖²_h against the run with 5³ Gauss points is 1.1·10⁻⁶, 2.2·10⁻⁸ and 3.7·10⁻¹⁰ for the three grids.
- **The 0.184 of the note** is the lowest level 5 on the points of a 6³ grid, which has no point near 0.8127. With the same 6³ density and a
  scan of the line the gap is 0.1722, so 0.012 of the difference is the missing point and 0.0005, of the other sign, the density.

The gap is above 0.12, so the study goes on.

## 2. Columns and degrees

R = ⟨‖HU − UX‖²⟩ and q = ⟨‖S − 1‖²⟩ of the trial frame, with the density of the 5³ Gauss points. The columns come from 213 k-points
(singular values: 3.3·10⁻⁶ at 100, 7.9·10⁻⁷ at 120, 7.2·10⁻⁸ at 160). "Inside" is the part of R on |G| ≤ K. All floats, in Ry².

**R against K and r, exact frames** (no polynomials; 5 Gauss points per axis):

| K | r = 90 | 100 | 110 | 120 | 130 | 140 | 150 | 160 | 200 | 240 | floor beyond K |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 21 | | | | 2.0e-7 | | | | | | | 1.9e-7 |
| 22 | 1.55e-7 | 8.3e-8 | 5.9e-8 | 4.9e-8 | | | | | | | 4.3e-8 |
| 23 | 1.23e-7 | 5.1e-8 | 2.6e-8 | 1.6e-8 | | | | | | | 1.0e-8 |
| 24 | | | | 7.9e-9 | 4.4e-9 | 3.0e-9 | 2.4e-9 | 2.1e-9 | 1.9e-9 | 1.9e-9 | 1.9e-9 |
| inside, any K | 1.1e-7 | 4.0e-8 | 1.6e-8 | 5.9e-9 | 2.5e-9 | 1.1e-9 | 4.8e-10 | 2.1e-10 | 1.5e-11 | 1.3e-12 | |

More columns do not go below the floor, which falls by 4 to 5 for each bohr⁻¹. At K = 24 it alone is 0.044 µRy of width.

**The part of R from the degrees** (`degrees.py`, r = 120, K = 24, 8 Gauss points per axis):

| degrees | R of the degrees | q | | degrees | R of the degrees | q |
|---|---|---|---|---|---|---|
| 10-8-6 | 8.6e-7 | 2.2e-7 | | 13-8-6 | 1.1e-8 | 1.3e-9 |
| 10-10-6 | 8.6e-7 | | | 14-8-6 | 7.9e-9 | 1.2e-9 |
| 11-8-6 | 1.3e-7 | 3.7e-8 | | 16-8-6 | 4.7e-9 | 9.5e-10 |
| 12-6-4 | 5.0e-7 | 1.2e-7 | | 14-10-6 | 4.7e-9 | 7.2e-10 |
| 12-8-4 | 2.5e-7 | 5.6e-8 | | 14-10-8 | 3.5e-9 | 3.2e-10 |
| 12-8-6 | 2.6e-8 | 5.9e-9 | | 16-10-8 | 3.4e-10 | 8.1e-11 |
| 12-10-8 | 2.2e-8 | 5.1e-9 | | | | |

The parts add up: 10-8-6 gives 8.63e-7 + 8.7e-9 against 8.71e-7 for the whole frame. The axis from Γ outwards needs the highest degree.
The note had 2.3e-7 for 10-8-6, 3.0e-8 for 12-10-8 and 7.5e-9 for 14-12-10.

**R of the whole frame for the two choices**, not the sum of the parts:

| width wanted | K | r | degrees | d | R, 8 points per axis | R, 10 points | q, 10 points | width, µRy per cell (estimated) |
|---|---|---|---|---|---|---|---|---|
| about 1 µRy | 23 | 110 | 12-8-6 | 8 | 5.39e-08 | 5.97e-08 | 7.7e-09 | **1.46** (1.1 with δ = 0.7 of the gap) |
| about 0.1 µRy | 24 | 140 | 16-10-8 | 9 | 3.57e-09 | 3.90e-09 | 1.7e-10 | **0.0929** (0.067 with δ = 0.7 of the gap) |

width = 2R/δ + 4 m̄ q + 4 n e with δ = half the gap, m̄ = 1.67 and n = 4. The values 4 n e = 2.9e-8 (d = 8) and 1.5e-9 (d = 9) are those of the
separate work on the projectors, which is not merged at this commit. The width per atom is half of it. "Cheapest" is among the shapes scanned here.
The width leaves out the error of the trial density (below) and the rounding.

From 8 to 10 Gauss points R grows by 11 % and 9 %, since the points move closer to Γ and to the faces. Take R as known to 10 or 20 %. Near
the two choices: K = 24, r = 140 with 14-10-8 has R = 6.7e-9 (0.16 µRy) for 12 % fewer Gauss points, and with 14-10-6 8.0e-9 (0.19 µRy);
K = 22 in place of 23 adds 3.3e-8 to R (0.8 µRy) and saves little, since the count of waves hardly enters the cost.

**Trial density:** the density term between the 5³ density and that of exact frames at 8 Gauss points per axis (r = 120) is 1.2·10⁻¹⁰ Ry, or
0.0001 µRy. The density in hand is good enough for both choices.

## 3. Lemma 7 with all its terms

`mesh.py`: E (the coupling to Q), b, r, one T per cell and the loss (1 + C₂/2)L with C₂ = 1.8. All floats. β' = top + share · gap, with the
refined edges of section 1. b = 33.80 Ry, J below 15 Ry (88 to 90 waves), η = 0.03.

| m | cells / points | L | share of the gap | block | smallest c | smallest margin (float, Ry) | |
|---|---|---|---|---|---|---|---|
| 2 | 24 / 18 | 1/4 | 0.25 | 60 Ry | 17.6 | -0.0332 | fails |
| 2 | 24 / 18 | 1/4 | 0.5 | 60 Ry | 17.6 | -0.0769 | fails |
| 2 | 24 / 18 | 1/4 | 0.5 | 90 Ry | 53.5 | -0.0667 | fails |
| 3 | 81 / 40 | 1/4 | 0.5 | 50 Ry | 9.8 | -0.0492 | fails |
| 3 | 81 / 40 | 1/4 | 0.5 | 60 Ry | 17.1 | +0.0051 | holds |
| 3 | 81 / 40 | 1/4 | 0.5 | 60 Ry, J 25 Ry | 17.1 | +0.0065 | holds |
| 3 | 81 / 40 | 1/4 | 0.7 | 60 Ry | 17.1 | -0.0298 | fails |
| 3 | 81 / 40 | 3/8 | 0.5 | 60 Ry | 17.1 | -0.0239 | fails |
| 3 | 81 / 40 | 3/8 | 0.5 | 90 Ry | 53.5 | -0.0218 | fails |
| 4 | 192 / 75 | 1/4 | 0.5 | 60 Ry | 17.1 | +0.0288 | holds |
| 4 | 192 / 75 | 1/4 | 0.7 | 60 Ry | 17.1 | -0.0061 | fails |
| 4 | 192 / 75 | 1/4 | 0.8 | 60 Ry | 17.1 | -0.0235 | fails |
| 4 | 192 / 75 | 3/8 | 0.5 | 60 Ry | 17.1 | +0.0125 | holds |
| 6 | 648 / 196 | 3/8 | 0.7 | 60 Ry | 16.7 | +0.0090 | holds |

- L is taken in two forms. "3/8" is 3/8 of the longest edge squared, which `gaproute_bands/gap_cells.py` uses. "1/4" is the squared radius of
  the ball on the longest edge. It holds the cell (the program tests that), and Σ tᵢ|kᵢ − k|² ≤ Σ tᵢ|kᵢ − p|² ≤ radius² for its centre p. It is
  1.5 times smaller, but the checker would need that line added and proved again.
- **With the checker's own L, m = 4 is enough for β' in the middle of the gap**: 192 cells, 75 points, blocks of at most 631 waves. Argon needed 24
  cells with blocks of at most 2190 waves. The coupling to Q does not decide here: c ≥ 17 Ry, and a block of 90 Ry in place of 60 gains 0.002
  to 0.010 Ry. A block of 50 Ry is too small. The loss decides.
- **𝒫:** 60 Ry, about 640 waves, r ≤ 6.9 Ry. J from 15 to 25 Ry gains 0.001 Ry.
- **β':** the width has 2R/δ with δ = β' − (top of M), so a higher β' saves columns and degrees. m = 6 (648 cells, 196 points) holds at 0.7 of the gap with the
  checker's own L, and makes the R term 1.4 times smaller for 164 CPU s in floats against 51 for m = 4. m = 4 fails there even with the smaller L.
- **ν** enters the width only by m̄ ≥ ν − bottom, and has to lie above the top of M. Just above the top is best: ν ≈ 2.1175 (float), m̄ ≈ 1.67.
- **T has to be chosen by cell.** The lowest empty level is at 0.8127 of Γ–X and not at Γ. In most cells the T from the weakest vertex gives the best
  margin; the centre and the mean over the vertices win in the others. `gap.py` takes the vertex nearest to Γ.

## 4. Cost

The rule of `../argon_float/estimate.py`, with two projector columns for five. `timing.py` times the forms and transforms at the chosen sizes on
40 quadrature points, one thread; the counts of points scale them. The rule on the two argon runs that were made:

| argon run | rule (estimated) | measured | rule / measured |
|---|---|---|---|
| coarse, d = 9 | 0.94 CPU h | 0.74 CPU h | 1.27 |
| fine, d = 9 | 2.89 CPU h | 1.78 CPU h | 1.62 |

So the rule is too high by 27 % and 62 % in these two cases. For diamond:

| choice | waves | Gauss / Chebyshev points | Gauss points | Chebyshev points | products with projectors | rest | total (estimated) | arrays |
|---|---|---|---|---|---|---|---|---|
| about 1 µRy | 15665 | 80640 / 117711 | 3508 s | 1639 s | 53 s | 48 s | **1.5 CPU h** | 0.35 GB |
| about 0.1 µRy | 17933 | 148512 / 208845 | 8047 s | 2931 s | 88 s | 69 s | **3.1 CPU h** | 0.48 GB |

- If diamond errs as argon did, the runs take 0.9 to 1.1 and 1.9 to 2.4 CPU h. The machine was shared during the timing, and
  the least of three repeats counts. At r = 110 the repeats agree to about 10 %. At r = 140 they scatter: with the slowest repeat of each kind the sum
  per point is 90 ms in place of 68, so 3.1 CPU h could be about 4.
- **Memory:** the argon runs took 2.89 and 3.46 GiB where the arrays alone were estimated at 0.52 and 0.99 GB. With the same 2.4 to 2.5 GB on top,
  diamond needs about 3 GB (estimated).
- **Gap half:** not in the total, and not timed with verified arithmetic. m = 4 takes 51 CPU s in floats, m = 6 164 s. Argon took about two minutes with verified
  arithmetic for 24 cells of up to 2190 waves, so minutes and not hours are expected.
- **Against the note** (13 CPU h, 0.10 µRy per atom at r = 160, 14-12-10, d = 10): 0.046 µRy per atom for about 3 CPU h. The gain comes from fewer columns, from
  low degrees on the other two axes, from d = 9, and from two projector columns. Scaled from helium as in the note, by
  `../gaproute_general/costs.py`, the same choice would be 7.9 CPU h.

## 5. What in `gaproute_bands/` is written for argon

Read at the commit this folder starts from; nothing was changed. Three facts stand behind most rows. **Two atoms:** v and the projectors carry
structure factors, v(Rg) = χ(R, g) v(g) with χ not always 1 for the 24 operations that contain the glide (eighths of a turn, where
`gaproute/core.py` counts twelfths). **Columns:** √2 β cos(G·τ) and √2 β sin(G·τ), real and two in number; √2 and the phases are irrational and need
rounding with a bound. **No p channel.** Real coefficients stay, since the origin is at the bond centre.

| file, lines | written for argon | change needed |
|---|---|---|
| `energy.py` 57–61 | ion, crystal and `SYSTEMS` entry of argon | an entry for diamond: two atoms, Z = 4, r_loc, C1, C2 |
| `energy.py` 92–93, 119, 125–131, 501–506 | structure factor in twelfths; characters 1 or (−1)^g₃ | eighths; the characters of the glide of diamond |
| `energy.py` 163–172 | `nonlocal_symmetry`: one atom at the origin, χ = 1, h of 5 × 5 | the same statement for two columns that a glide mixes by signs; this needs a proof as well as code |
| `energy.py` 603–615, 704 | the branch with projectors and its help text | reach it for diamond |
| `../gaproute/core.py` 169–181, 199–217, 237, 275 | characters, the 12 values of the structure factor, `% 12` | as for `energy.py`; the file is shared with helium, so its records have to be kept in mind |
| `taylor.py` 22–24, 112, 131–144, 169–170 | constants and bounds from `gaproute_projectors/bounds.py`; one atom; five columns | the bounds of the separate work on the projectors of diamond; two columns with phases, rounding in `eta` |
| `taylor.py` 115, 145, 153, 157–158, 216, 219, 223–231, 246–249, 255, 259–267 | the number 5 | the number of columns, here 2 |
| `gap_model.py` 36, 43, 45, 137–139 | bounds import, Z, r_loc, C1, C₂ of the curvature, crystal "ar" | the values of carbon, C2 of the pseudopotential, and the proved curvature constant |
| `gap_model.py` 71, 78–83, 147–161, 197–230 | stars under 48 operations with one value of v | the sign χ for each member; v² = (v ∗ v) has it too |
| `gap_model.py` 164–183 | local part without structure factor and C2, and its tail | both |
| `gap_model.py` 255–296 | root of h, radial functions for l = 0 and 1, rows without phases, Gram matrix of all rows for one atom | one radial function; phases; the terms between the two atoms in the Gram matrix |
| `gap.py` 39–49, 56–63 | class `Argon`, tables by star | a class for diamond; the signs |
| `gap.py` 104–110 | five columns, V₋ = 0 | two; h > 0, so V₋ = 0 stays |
| `gap.py` 112–115 | T from the vertex nearest to Γ | T from the weakest vertex, the centre or the mean (section 3) |
| `gap.py` 161–163, 169–170, 226 | texts; defaults β', η = 0.03, 15, 62 | β' of diamond; η, 15 and about 60 can stay |
| `gap_cells.py` 17 | wedges from the argon bounds | the import; lattice, cells and L = 3/8 edge² are the same |
| `make_argon.py` 35–44, 101–123, 126–140, 155–159 | crystal, channels, representatives without χ, small test case | a maker for diamond |
| `direct.py` 68, 78, 91 | symmetrisation with χ = 1, argon | χ, diamond |
| `gap_sample.py` 37–38, 60, 69 | a = 10.04, crystal "ar" | diamond, and points near 0.8127 of Γ–X |
| `join.py` 62, 74–75, 82, 88, 331–333, 344–352 | argon defaults, class and texts | diamond |
| `join.py` 171–183, 192 | one atom at the origin, C2 = 0, h of 5 × 5, five rows | two atoms, C2, h of 2 × 2, two rows |
| `join.py` 217–223, 229–233 | v of the two halves compared by star without structure factor; its tail | with structure factor and C2 |

Nothing to change: the band count (4 in both), the wedges, `gap_lemma7.py`, `gap_floats.py`, and the squares of v in `gap_model.py`.
The rows on χ hold the work. The separate work on the projectors should fix the convention for the signs before code is written.
