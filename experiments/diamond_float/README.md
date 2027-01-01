# Diamond by the gap route, measured in floats

Reduced Hartree-Fock (no exchange, no correlation), GTH-PADE carbon q4, a = 3.566810 Å. Every number on this page is a float or an estimate.
Nothing here is an enclosure, and nothing is a statement about real diamond. Energies in Ry per cell of two atoms, lengths in bohr.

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
- **k-grid:** 6³ → 8³ → 10³ changes the energy by −1.2·10⁻³ and −1.3·10⁻⁴; 10³ and the Gauss points differ by 1.0·10⁻⁶. The density term
  0.5‖Δρ‖²_h against the run with Gauss points is 1.1·10⁻⁶, 2.2·10⁻⁸ and 3.7·10⁻¹⁰.
- **The 0.184 of the note** is the lowest level 5 on the points of a 6³ grid, which has no point near 0.8127. With the same 6³ density and a
  scan of the line the gap is 0.1722, so 0.012 of the difference is the missing point and 0.0005, of the other sign, the density.

The gap is above 0.12, so the study goes on.
