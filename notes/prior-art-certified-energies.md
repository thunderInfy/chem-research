# Prior art for our proven energies

28 and 30 December 2026. For three results of ours this note names the closest published work, what it proves and what it takes away from us. On 30 December we searched
for work that would break our claims, not for support. A: the energy per cell of a helium crystal ([rhf-local-psp.md](rhf-local-psp.md), [nband-zone.md](nband-zone.md)). B: the well depth of H₂
([h2-well-depth.md](h2-well-depth.md)). C: atoms and molecules with two electrons at fixed nuclei ([two-electron-helium.md](two-electron-helium.md), [h2-exact.md](h2-exact.md), [hehp-exact.md](hehp-exact.md)).

*Added on 1 January 2027.* Where this note compares crystals, "ours" means the helium models. Since then we have an energy interval for a model of fcc argon, with eight valence electrons per cell and a published nonlocal pseudopotential, and a lower bound on the gap of its trial operator over the whole zone ([T11](theorems.md#11-fcc-argon-by-the-gap-route)). So three things listed below as theirs and not ours are no longer missing on our side: nonlocal projectors, eight electrons per cell, and a gap bound over the whole zone, ours for an operator made from a trial density and not for a self-consistent minimiser. xc in the local density approximation, proofs checked by a machine, several materials and positive temperature still are. The search of the literature for argon was made the same day and is in the note named next; we claim no priority.

**Since 1 January 2027** three more results have their own note, [prior-art-gap-route.md](prior-art-gap-route.md): D, the argon interval; E, the gap route; F, the difference of hcp and fcc helium. In short:

- D: we found no other interval for the total energy over the whole zone with a nonlocal pseudopotential, but Wang and Yang have proved *band gaps* over the whole zone with one, for three materials.
- E: nearly every step is known from others; the combination we did not find.
- F: we found no other proved energy difference of two crystal structures in an electronic model; for classical lattice energies there are such proofs.

The same day we brought result A up to date here: the gap route gives much narrower helium intervals since 31 December 2026. Changed passages carry the date.

**Answer.**

- **C, helium: our interval has been beaten, and it was before we computed ours.** Shelley, Yang and Tartakovsky (November 2026) prove −2.903724674 < E(He) < −2.903724372 Ha, about 120 times narrower than ours, by the same inequality with the same separator,
  in exact arithmetic, with public code. We may claim nothing for helium. For Li⁺, HeH⁺ and H₂ we found no interval with controlled rounding.
  Four sources read later on 30 December do not change this. They have lower bounds for atoms and molecules with many more electrons than ours, but those for the atoms B, C, O and F are one-sided for the neutral atoms, and those for molecules hold only in a finite set of orbitals.
- **A: we found nobody with all four error parts, nor with the other three for a potential that is not self-consistent.** Wang and Yang (2026) have three of the four, checked in Lean. They are stronger than we are in the proofs, in xc and in the number of materials; the k-grid is ours, and since 31 December our intervals are also the narrower ones, for other crystals. A newer version of their paper, dated 22 December,
  still says that the k-grid error is not bounded. The mechanism of our k-grid bound is Gontier and Lahbabi's (2016). That holds for the older route; the gap route of 31 December has no k-grid error to bound.
- **B: lower bounds for the curve of H₂ were published in 1967**, at eight distances, by Jennings, who also says how an upper bound on a well depth would follow. They are about 900 times wider than ours at R = 1.4, stop at those distances, and their rounding is not controlled.
  The concavity we use was proved for atoms in the 1970s. We found no earlier proven bound on the well depth from above that is near the true value.

**Words.** *rHF*: Hartree–Fock without exchange, which is Kohn–Sham with the exchange-correlation (xc) term set to zero. *Basis*: the error of a finite
set of plane waves or Gaussians. *k-grid*: the error of replacing the integral over the Brillouin zone by a finite sum. *SCF*: the error of stopping
the self-consistency loop. *Rounding*: floating-point error, including that of the eigenvalue solver. *Γ*: the single k-point 0. *D_e*: energy of two H atoms minus the lowest energy of H₂ with fixed nuclei. 1 Ha = 2 Ry.

Labels: **[theirs]** the source says it; **[ours]** we infer it from the source and may be wrong. "Rigorous in principle" means: the formula is a proven bound, but it was evaluated in ordinary floating-point numbers.

## 1. The closest work

### A. Energy per cell of an infinite crystal

Ours: rHF, helium with a published local pseudopotential, three dimensions, all four parts bounded. Since 31 December 2026, by the gap route ([theorems.md](theorems.md), Theorem 10):
fcc: −1.40582179996821 ≤ E ≤ −1.40582178656702 Ry per cell, width 6.7e-9 Ha. hcp: −2.81185848654409 ≤ E ≤ −2.81185843609208 Ry per cell of two atoms, width 2.5e-8 Ha.
Before that, by the older route: fcc [−1.40586310, −1.40535577] Ry, width 2.54e-4 Ha; hcp [−2.811899865, −2.811314105] Ry, width 2.93e-4 Ha. For argon see [the other note](prior-art-gap-route.md). Checker and certificates are public; the proofs are on paper.

| Work, and what we read | What it proves | Basis / k-grid / SCF / rounding; width; code or proof | Ours adds | It has, we lack |
|---|---|---|---|---|
| **Wang and Yang (2026)**, [arXiv 2612.27284v1](https://arxiv.org/abs/2612.27284): in full. The [102-page version of 22 December](https://smu-diga.github.io/formal-in-silico-programme/assets/paper.pdf) on their programme page: the passages on rHF, energies and the k-grid only | rHF silicon with a model potential, 3D: the infimum of the discrete energy over all finite plane-wave sets | yes / **no [theirs]**, fixed k-points / yes / yes; 2.2e-4 Ha; checker proved in Lean; code and certificates not released | the k-grid; a published pseudopotential; the numbers can be inspected | machine-checked proofs; 8 electrons per cell; LDA and nonlocal potentials for the discrete model (silicon per cell to 8.1e-8 Ha); band gaps over the whole zone, for silicon, GaP and AlP (added 1 January 2027) |
| **Gontier and Lahbabi (2016)**, [arXiv 1507.00316v2](https://arxiv.org/abs/1507.00316): in full | rHF insulators, 3D: the k-grid error of energy and density falls like e^(−αL) | no / **yes** / self-consistent model, but no error of a stopped loop / no; no certified number | a number, and the other three parts; the gap is proved, not assumed | a theorem for every rHF insulator, and the exponential rate |
| **Bordignon et al. (2025)**, [arXiv 2409.11769v2](https://arxiv.org/abs/2409.11769): nearly in full | convex mean-field models, periodic: how far a computed energy lies above the minimum | yes, given a bound on the gap / no [theirs] / yes / no; bound over error 1.07 for silicon | the k-grid; rounding; a proven lower bound for the empty levels | a method near to what plane-wave codes do, far tighter on basis and SCF |
| **Herbst, Levitt and Cancès (2020)**, [arXiv 2004.13549v2](https://arxiv.org/abs/2004.13549): in full | band energies of silicon in a given potential | yes, with one exception / no / no / yes, interval arithmetic; no total energy | total energy; k-grid; SCF | silicon, and very narrow bounds on bands |
| **McBee (2026)**, [doi 10.5281/zenodo.25645594](https://doi.org/10.5281/zenodo.25645594): abstract only | uniform electron gas at r_s = 1, true Coulomb repulsion, infinite system: energy per electron in [0.20517908, 0.64678528] Ha | — / — (the infinite limit is taken) / — / exact rationals; 0.44 Ha | a crystal, with basis and SCF errors; a far smaller width | the exact repulsion of electrons instead of a mean field |

Nothing we found treats the four parts together, in one dimension either. In 1D, Wang and Yang prove that the limit of the cutoff is the energy of the continuum model, for a fixed grid of k-points.
We also found no energy with basis, k-grid and rounding bounded for a *given* potential.

### B. Well depth of H₂ over all distances

Ours: 0.174473699 ≤ D_e ≤ 0.174564753 Ha, width 0.091 mHa ([`h2-well-depth.md`](h2-well-depth.md)), from a proven lower bound on the curve for every R > 0.

| Work, and what we read | What it proves | Range of R; width; rounding; code | Ours adds | It has, we lack |
|---|---|---|---|---|
| **Jennings (1967)**, [doi 10.1063/1.1841057](https://doi.org/10.1063/1.1841057), J. Chem. Phys. 46, 2442: in full (2 pages) | lower bounds for the energy of H₂, and of He₂²⁺, by Miller's method | **eight distances**, 0.6 to 4 bohr. At 1.4: −1.214 below, −1.1745 above, a gap of 39 mHa. Rigorous in principle; approximate H₂⁺ functions, integrals to about three digits | all R, not eight points; 900 times narrower at 1.4; rounding; a bound on D_e as a statement | the excited state of He₂²⁺. For it Jennings writes: "We could obtain an upper bound to D_e for the excited state but the accuracy of the lower bound does not warrant it." (p. 2443) |
| **Rebane (1973)** and **Narnhofer and Thirring (1975)**: citation only, in Lieb and Simon (1977), who credit them | the ground-state energy of *atoms*, suitably scaled, is concave in the nuclear charge | — ; no numbers known to us | the same argument for the distance of two nuclei, turned into bounds with numbers | priority for the idea |
| **Goel (2026)**, [Hexagon 2612.07196v1](https://hexagonmath.org/2612.07196): section 2 up to theorem 2.1, the rest by keyword | electrons and moving nuclei in a volume V: at fixed entropy E V^(1/3) is concave in V^(−1/3), and two known states bound what lies between | every V; not a potential curve; no certified number | fixed nuclei; certified numbers | temperature, relativity, matter in bulk |
| **Hofacker (2026)**, [arXiv 2610.34480](https://arxiv.org/abs/2610.34480): in part | a lower bound for the energy of any molecule, the same for all positions of the nuclei (their eq. 25) | **all R**, but very weak; analytic | a bound near the true curve | any molecule |

Two consequences. (i) *Some* finite upper bound on D_e over all R follows from Hofacker's bound, and from older proofs of the stability of matter [ours]. So we may not write that there was none, only that we found none near the true value.
(ii) Jennings' eight values suggest D_e ≲ 0.214 Ha, but without a bound between the points this proves nothing [ours].

The pieces of our proof. *Concavity of R²E(R)*: we found it stated for no molecule, but it is the known argument, and we claim no priority. *Temple's inequality weighted with r₁₂, or with the repulsion weakened to s/r₁₂*: we found neither for two electrons. Near to it are the projection method of Thirring's school,
which also uses r₁₂ as the inverse of the repulsion (Richard, Fröhlich, Graf and Seifert 1993, [arXiv nucl-th/9305013](https://arxiv.org/abs/nucl-th/9305013), read; it proves that H₂ with moving nuclei is stable), and a Cauchy–Schwarz inequality weighted with a distance in Shelley et al. (2026).

### C. Two electrons at fixed nuclei

Ours, in Ha, rounding controlled by exact rational and ball arithmetic:

| | interval | width |
|---|---|---|
| He | −2.903759580 ≤ E ≤ −2.903724105 | 0.036 mHa |
| Li⁺ | −7.279935371 ≤ E ≤ −7.279913170 | 0.023 mHa |
| H₂, R = 1.4 | −1.174517191 ≤ E ≤ −1.174475425 | 0.042 mHa |
| HeH⁺, R = 1.46 | −2.979001498 ≤ E ≤ −2.978704196 | 0.30 mHa |

| Work, and what we read | What it proves | Width; rounding; code | Ours adds | It has, we lack |
|---|---|---|---|---|
| **Shelley, Yang and Tartakovsky (2026)**, "Sharp Ionization Bounds for Helium and Lithium", [Hexagon 2611.00325v1](https://hexagonmath.org/2611.00325): pp. 1–4, sections 5 and 6, parts of appendices B and E. Code: [doi 10.5281/zenodo.24130570](https://doi.org/10.5281/zenodo.24130570), 1.1 GB, not run | lemma 5.3: −2.903724674 < E(He) < −2.903724372. Also lower bounds for three electrons, and that He binds at most 2 and Li at most 4 electrons | **3.0e-7 Ha**, against our 3.55e-5. Temple with the separator −5/2, which is our −5Z²/8; 372 coefficients, exact rational integrals. No proof assistant; drafted by AI models; we saw no peer review. Some of their other results use floating point under stated assumptions | nothing for He but a second, independent program that runs in 1.5 s. Li⁺, H₂ and HeH⁺, which they do not treat | the width; three electrons (−7.493955380 < E(Li)); sharp electron counts |
| **Bazley (1960)**, [doi 10.1103/PhysRev.120.144](https://doi.org/10.1103/PhysRev.120.144): abstract, and as quoted by Liang (2026) | lower bounds for He: −3.0637 for the ground state, −2.1655 for the next, and with these −2.9037474 from Temple | 2.3e-5 Ha below the true value; ours is 3.5e-5 below. Not certified | rounding | a tighter lower bound in 1960, and a better separator |
| **Kinoshita (1959)**, [doi 10.1103/PhysRev.115.366](https://doi.org/10.1103/PhysRev.115.366): abstract | He: −2.9037467 from below | 2.2e-5 Ha below. Not certified | rounding | a tighter lower bound in 1959 |
| **Porras, Feldmann and King (1999)**, Int. J. Quantum Chem. 71, 455: equation 1, as recorded in [two-electron-scoping.md](two-electron-scoping.md) | quote as the best Temple bound for He −2.90372437703413 | about 1e-14 Ha below the published energy. Not certified | rounding | about nine more digits |
| **Nakashima and Nakatsuji (2008)**, Phys. Rev. Lett. 101, 240406: read | Temple-type lower bound for He with very many digits | separator not proven, rounding not controlled | proven separator; rounding | far more digits |
| **Pollak and Martinazzo (2021)**, [doi 10.1021/acs.jctc.0c01301](https://doi.org/10.1021/acs.jctc.0c01301) (introduction, section 2), [doi 10.1021/acsphyschemau.1c00018](https://doi.org/10.1021/acsphyschemau.1c00018) (read) | lower bounds tighter than Temple's from the same data | bound holds under a condition; rounding not controlled | proven conditions; rounding | better convergence |
| **Jennings (1967)**, see B | H₂ and He₂²⁺ | 39 mHa at R = 1.4; not certified | 900 times narrower; rounding | eight distances with one method |
| **Liu (2026)**, [arXiv 2608.25760](https://arxiv.org/abs/2608.25760): introduction, sections 2, 3 and 11 | H₂⁺ and linear H₃²⁺, one electron | width below 1.5e-50 for H₂⁺; interval arithmetic | the second electron | far more digits |
| **Shelley, Yang and Tartakovsky (30 December 2026)**, "Sharp ionization bounds for boron, carbon, oxygen and fluorine", [Hexagon 2612.12124v1](https://hexagonmath.org/2612.12124), 62 pages: sections 1–3 and 9, parts of 6 and of appendices G and I; the rest by keyword | lower bounds for the neutral atoms: B −24.65930, C −37.876, O −75.103, F −99.8139 Ha. Upper bounds for the anions: B⁻ −24.66075, C⁻ −37.8865, O⁻ −75.1111, F⁻ −99.8500 Ha. So each of the four binds exactly one extra electron | see below the table. Checked by a Python program, 26 jobs; the large matrices in floating point, with error bounds under stated assumptions. No proof assistant. "The analysis and code await independent review." Not run by us | narrower bounds, as far as we can tell; two-sided bounds for neutral systems; molecules | 5 to 10 electrons; sharp electron counts |
| **FormalChem Collaboration and Hu (2026)**, "An improved rigorous ionization bound for beryllium", [aiXiv 2612.09697v3](https://aixiv.online/abs/2612.09697v3), 24 pages: abstract, sections 8–11, part of 7 | Be binds at most 6 electrons; whether it binds 5 or 6 is left open. On the way E(Be) ≤ −14.4577 Ha. In a side remark (section 9), Temple's inequality for Be²⁺, two electrons: E > −13.655794 Ha, **if** the next level is above −10 Ha, which is "not proved in this paper" | Be²⁺: 0.24 mHa below their trial energy; exact rationals, not in Lean. The finite certificates are checked in Lean, but the main theorem there assumes a model of the atom that is not shown to exist | a proven separator, so bounds without a condition | the count for Be; part of the proof in Lean |

**The bounds for B, C, O and F.** The paper does not say how far they are from the true energies. For B and C the estimates −24.65391 and −37.8450 Ha, seen in a search excerpt of a [NIST review](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=932142), put them about 5 and 31 mHa
below [ours]; for O and F we looked up no value. The paper gives no separate upper bound for the neutral atoms, so no interval. For the anions its inequality (2.2) also gives a lower bound, which makes intervals 0.10 to 0.17 Ha wide [ours]. For nitrogen it has an upper bound, −54.5848 Ha.
In the parts we read, and in a search for words in the rest, there is nothing on H₂, HeH⁺, Li⁺ or a crystal.

**Lower bounds in a finite set of orbitals.** The [chemlower board of QArena](https://qarena.ai/b/chemlower) (December 2026; problem page and description of the verifier read, the verifier's code not) collects certificates for lower bounds, checked in exact integer arithmetic. The certificate writes the
Hamiltonian minus the bound as a sum of squares, up to a remainder that is bounded too. A twin board, "sciup", collects upper bounds for most of the systems. A text on the page says that the two together enclose the full-CI energy, that is the exact energy *within the given orbitals*. We confirm the restriction:

- *What it has and we lack:* many correlated electrons. The records on 30 December: an iron–sulphur cluster Fe₄S₄ with 54 electrons in 36 orbitals, ≥ −327.521743 Ha, with −327.081696 as certified upper value; Fe₂S₂ with 30 electrons in 20 orbitals, ≥ −116.693379 Ha, with −116.596856 above;
  N₂ stretched to 1.8 Å in the STO-3G basis, 13 mHa below full CI; a ring H₈, 17 mHa below; a 4×4 Hubbard model. For stretched N₂ and H₈ we saw no certified upper value.
- *What it leaves out:* the error of the basis or of the choice of active orbitals. More orbitals lower the energy, so a lower bound of this kind is **no** lower bound for the molecule itself. The integrals are inputs: each printed decimal is taken as exact, and those for STO-3G come from an ordinary
  floating-point program. The page does not say that the verifier is formally proved.
- *Its closest reference:* Rubin, Low and DePrince (2026), [arXiv 2602.05069](https://arxiv.org/abs/2602.05069): abstract only. Sums of squares, linked to reduced density matrices, for Hubbard models, molecules and iron–sulphur clusters. By the QArena page their value for Fe₄S₄, about −327.931 Ha, is floating point.

The oldest works answer the question on width: with Temple's inequality helium reached 2e-5 Ha in 1959 and about 1e-14 Ha by 1999, and what was missing was certified arithmetic. That gap was closed for helium by Shelley et al. (2026).
A Lean proof of a bound for helium-like ions also exists as a [pull request](https://github.com/facebookresearch/atlas-lean/pull/59195) of 18 December 2026 (page read). It drops the repulsion, so it gives about −4 Ha for He [ours]. For the Lean libraries FormalChem and chemlib see section 6, item 5.

## 2. What we may write

**A.**

> In what we read (searches of 28 and 30 December 2026), we found no earlier enclosure of the energy per cell of an infinite crystal that covers the k-grid error together
> with basis truncation, self-consistency and rounding. The closest work is Wang and Yang (2026), whose machine-checked interval for a reduced Hartree–Fock
> silicon model covers the basis limit, self-consistency and rounding, for a model potential on a fixed set of k-points; they state that the k-grid error is not bounded.

The two sentences belong together; the first alone would hide the nearest work. A paper should also say that the model is rHF for wide-gap crystals of helium and, since 1 January 2027, of argon. Where it uses the older route it should say that the exponential k-grid bound goes back to Gontier and Lahbabi (2016); for the gap route see section 4 of [the other note](prior-art-gap-route.md).
Do not write "at Γ" or "at zero temperature" as a statement of Wang and Yang: we infer both.

**B.**

> In what we read (searches of 30 December 2026), we found no earlier proven upper bound on the well depth of H₂ that is close to its true value. Jennings (1967) computed lower bounds for the energy at eight distances, without control
> of rounding and with a gap of about 39 mHa at R = 1.4. The concavity we use is a known scaling argument (Rebane 1973; Narnhofer and Thirring 1975; Goel 2026).

Rebane and Narnhofer–Thirring are cited here through Lieb and Simon (1977) until somebody has read them.

**C.**

> For helium a certified interval about 120 times narrower than ours was published before (Shelley, Yang and Tartakovsky 2026). For Li⁺, H₂ and HeH⁺ we found no interval with controlled rounding in what we read; lower bounds
> without such control exist, for H₂ since at least 1967 (Jennings).

Where the text speaks of molecules in general, add that certified lower bounds in a fixed set of orbitals exist for far more electrons (Chaykin et al. 2016; the QArena board), and that they do not bound the energy of the molecule itself.

What we may **not** say:

- "new", "first" or "only", for any of the three;
- anything about precedent for the helium atom, except that others were better;
- that proven lower bounds stop at two or three electrons: there are some for B, C, O and F;
- that ours is the only certified crystal energy, or the only one with the basis limit included;
- that we are more accurate than Wang and Yang (2026), or more trustworthy: their proofs are formally checked and ours are not;
- that the exponential k-grid bound, the concavity or Temple's inequality is our idea;
- that no lower bound for the H₂ curve, or no upper bound on D_e, existed before;
- anything about precedent for real materials, or for Kohn–Sham with xc, where our result says nothing.

## 3. Unread, and what could change the conclusion

Most important first. "Not obtained" means we found no free copy.

For A:

1. **The certificates and Lean statements behind claims C29–C33 of Wang and Yang.** Announced for release, not public on 30 December, nor on 1 January 2027, as far as we could see. They would settle the k-points, the temperature and the value of the energy. The k-grid is on the authors' work list, and
   their paper changes every few weeks: look again before any paper of ours. Of the version of 22 December we have read only the passages named above.
2. Janes and Rendell (2008), Gaussian integrals with intervals, [doi 10.1109/CSE.2008.14](https://doi.org/10.1109/CSE.2008.14), and (2013), global optimisation of closed-shell Hartree–Fock, J. Global Optim. 56, 537,
   [doi 10.1007/s10898-012-9868-5](https://doi.org/10.1007/s10898-012-9868-5) (abstract read). Not obtained. The second may enclose the self-consistent energy of a molecule in a fixed basis; not crystals. Related: Lavor, Liberti, Maculan and Nascimento, EPL 77, 50006 (2007), a search hit.
3. McBee (2026), the full text behind the two electron-gas records, the second being [doi 10.5281/zenodo.25645630](https://doi.org/10.5281/zenodo.25645630).
4. Read only by keyword, so a remark could have escaped us: [arXiv 2111.01470](https://arxiv.org/abs/2111.01470) (practical error estimates; it says of a bound "This bound is not guaranteed", and keeps the k-grid fixed);
   [arXiv 2410.04943](https://arxiv.org/abs/2410.04943) (guaranteed bounds for linear problems with atomic orbitals, e.g. H₂⁺; nonlinear Hartree–Fock is left to later work);
   [arXiv 2104.09575](https://arxiv.org/abs/2104.09575) (spectra of periodic operators with error control, linear, no energy); [arXiv 2511.06957](https://arxiv.org/abs/2511.06957) (convergence of a regularised Kohn–Sham scheme).
5. Cancès, Chakir and Maday (2012), [arXiv 1003.1612](https://arxiv.org/abs/1003.1612): abstract, and a search for words. A priori error estimates for plane waves; the abstract speaks of "large enough energy cut-offs", and we saw no computed constant and no k-grid.
6. Dusson and Maday (2017), IMA J. Numer. Anal., and Maday and Turinici (2003), Numer. Math. 94, 739: not obtained. Cancès, Levitt and Thomas, [arXiv 2506.09595](https://arxiv.org/abs/2506.09595): abstract only.
   The journal version of Chaykin et al., [doi 10.1021/acs.jctc.0c00497](https://doi.org/10.1021/acs.jctc.0c00497).

For B:

1. **T. K. Rebane, Opt. Spektrosk. 34, 846 (1973)** (English edition p. 488), **H. Narnhofer and W. Thirring, Acta Phys. Austriaca 41, 281 (1975)**, and **W. Thirring, "Convexity Properties of Coulomb Systems", Acta Phys. Austriaca Suppl. XIV, 631–642 (1975)**, doi 10.1007/978-3-7091-8424-0_15. Not obtained, not read. Any of them may state the concavity for molecules too.
2. W. H. Miller, J. Chem. Phys. 42, 4305 (1965), the method behind Jennings (1967), and papers citing Jennings. A later one may cover a whole range of R.
3. P. G. Mezey, [doi 10.1002/qua.560220111](https://doi.org/10.1002/qua.560220111); J. D. Morgan and B. Simon (1980), [doi 10.1002/qua.560170609](https://doi.org/10.1002/qua.560170609); and [doi 10.1007/BF00533433](https://doi.org/10.1007/BF00533433): seen as search hits.
4. R. F. Borkman and R. G. Parr, J. Chem. Phys. 48, 1116 (1968): abstract only. M. Seifert, diploma thesis, ETH Zürich (about 1993), on the stability of H₂: citation only.

For C:

1. **The Zenodo record of Shelley et al.** We checked the last step of lemma 5.3 by hand, not their integrals. Whoever wants to cite their number as proven should run their checker.
2. N. W. Bazley and D. W. Fox, Int. J. Quantum Chem. 3, 587 (1969), [doi 10.1002/qua.560030506](https://doi.org/10.1002/qua.560030506); C. M. Rosenthal (1968), [doi 10.1002/qua.560020718](https://doi.org/10.1002/qua.560020718) (abstract: H₂⁺ and He);
   M. Walmsley and C. A. Coulson, Math. Proc. Camb. Phil. Soc., on lower bounds for helium; J. Goodisman, J. Chem. Phys. 47, 5247 (1967). Not obtained. They could hold narrower uncertified bounds for H₂ than Jennings'.
3. A. Lüchow and H. Kleindienst (1994), and H. Kleindienst and M. De Groot (1992), [doi 10.1002/qua.560440105](https://doi.org/10.1002/qua.560440105): Lehmann bounds with up to 920 functions, by citation and title. Bazley (1960) and Kinoshita (1959) beyond the abstracts.
4. The program of Shelley et al. for B, C, O and F, and the parts of the paper not named in table C.
5. The verifier of the QArena board: the download needs an account, and we made none. Rubin, Low and DePrince (2026) beyond the abstract. Two papers cited there on lower bounds from reduced density matrices: Zhao, Braams, Fukuda, Overton and Percus, J. Chem. Phys. 120, 2095 (2004), and
   Mazziotti, Phys. Rev. Lett. 108, 263002 (2012).
6. The Lean source of FormalChem, chemlib and FormalChem-Research. We read their documentation and lists of theorems only.

## 4. The wider table for crystals and mean-field models

"—" means the question does not arise. Our own results are the first two rows, for comparison (updated 1 January 2027).

| Work | Model | What is bounded | Basis | k-grid | SCF | Rounding | Largest system | How we read it |
|---|---|---|---|---|---|---|---|---|
| Our result, gap-route.md | rHF, published local pseudopotential, 3D crystal | energy per cell, both sides, width 6.7e-9 Ha for fcc (2.54e-4 Ha by the older route, rhf-local-psp.md) | yes | yes | yes | yes, but the checker itself is not formally verified | hcp He, 2 atoms, 4 electrons per cell | — |
| Our result, gap-route-general.md | rHF, published nonlocal pseudopotential, 3D crystal | electronic energy per cell, both sides, width 5.0e-9 Ha | yes | yes | yes | yes, same | fcc Ar, 1 atom, 8 electrons per cell | — |
| Wang and Yang (2026), [arXiv 2612.27284v1](https://arxiv.org/abs/2612.27284), the rHF claims C29–C33 | rHF, model local pseudopotential, 3D | infimum of the discrete energy over all finite plane-wave sets, both sides, width 2.2e-4 Ha | yes | no [theirs]; fixed k-points, Γ only [ours] | yes | yes, checker proved in Lean | fcc Si, 411 plane waves | in full; proofs and data not released; for the version of 22 December see section 5 |
| same, claims W80–W89 | LDA, published nonlocal pseudopotential | energy per cell of a self-consistent solution of the discrete model, width 8.0e-8 Ha | no | no [theirs], fixed 8×8×8 mesh | yes, the solution is only locally unique | yes, same | fcc Si, cutoff about 10 Ha | in full, as above |
| same, claims C02, C09 | rHF in one dimension | energy with the cutoff limit | yes | no, fixed grid | yes | yes, same | 1D model | in full, as above |
| Bordignon et al. (2025), [arXiv 2409.11769v2](https://arxiv.org/abs/2409.11769), [doi 10.1137/25M1735676](https://doi.org/10.1137/25M1735676) | convex mean-field models, rHF among them; periodic | distance from a computed energy to the minimum | yes, given a bound on the gap | no | yes | no | Si (xc potential frozen), 8 k-points; HF molecule in a box | nearly in full, with appendices A and B |
| Gontier and Lahbabi (2016), [arXiv 1507.00316v2](https://arxiv.org/abs/1507.00316) | rHF, 3D insulators | k-grid error of energy and density | no | yes, exponential rate; constants see section 5 | — | no | theorem, no certified number | in full |
| Cancès et al. (2020), [arXiv 1805.07144v2](https://arxiv.org/abs/1805.07144) | given potential, metals | k-grid and smearing error | no | yes, constants exist but are not computed | — | no | theorem and float tests | in part |
| Herbst, Levitt and Cancès (2020), [arXiv 2004.13549v2](https://arxiv.org/abs/2004.13549) | given potential, not self-consistent | band energies | yes; the bound on the gap assumes exact arithmetic inside the basis | no | no | yes, interval arithmetic, with that exception | Si, one cell | in full |
| Dusson et al. (2023), [arXiv 2008.10871](https://arxiv.org/abs/2008.10871) | linear periodic operators | eigenvalues, by a Feshbach–Schur map | yes, constants not explicit | — | — | no | theory and float tests | in part |
| Liu (2026), [arXiv 2608.25760](https://arxiv.org/abs/2608.25760) | one electron, bare Coulomb, whole space | lowest eigenvalues, both sides | yes | — | — | yes | H₂⁺, linear H₃²⁺ | introduction, sections 2, 3 (to theorem 1) and 11 |
| Chaykin et al. (2016), [Optimization Online 5730](https://optimization-online.org/wp-content/uploads/2016/11/5730.pdf) | molecules, reduced density matrices (RDM) | optimum of the RDM relaxation in a finite basis | no | — | — | yes, for given integrals [ours] | 47 molecules up to 16 electrons, and 8 larger instances | in part: sections 1–3, 5–7 |
| Janes and Rendell (2011), [doi 10.1021/ct200026t](https://doi.org/10.1021/ct200026t) | closed-shell Hartree–Fock, molecules | numerical error of the total energy, for given orbital coefficients in a fixed Gaussian basis | no [ours] | — | no [theirs] | yes, interval arithmetic | (H₂O)₅, 325 basis functions | in full |
| Baskerville (2026), FROST, [doi 10.26434/chemrxiv.15011318/v1](https://doi.org/10.26434/chemrxiv.15011318/v1) | Hartree–Fock atoms | energy, **upper** bound only | one side only | — | one side only | yes, exact integers | He (503 digits), Be (501) | the author's web pages, by keyword; the PDF would not load |
| Užulis and Gulans (2026), [arXiv 2606.20116v3](https://arxiv.org/abs/2606.20116) | full Hartree–Fock, all electrons, crystals | nothing is proved; about 3 µHa per cell estimated from convergence tests | estimated | estimated | estimated | no | 14 solids | abstract, introduction, solids section, k-grid part of the supplement |
| Veeraraghavan and Mazziotti (2014), [arXiv 1308.0272](https://arxiv.org/abs/1308.0272) | Hartree–Fock, molecules | energy in a basis, both sides, by semidefinite programming | no | — | yes | not known to us | not noted | abstract only |
| Gallistl et al. (2024), [arXiv 2402.06311](https://arxiv.org/abs/2402.06311) | Gross–Pitaevskii | ground-state energy, lower bound | yes | — | not known to us | not known to us | not an electron system | abstract only |
| Hoang, Plum and Wieners (2009), [doi 10.1007/s00033-008-8021-2](https://doi.org/10.1007/s00033-008-8021-2) | photonic crystal, linear | a band gap over the whole zone, computer-assisted; no integral over the zone | yes [ours] | yes, for the gap: finite grid and perturbation | — | yes, interval arithmetic [theirs] | 2D, 100 k-points | sections 5 and 6 of the [preprint](https://publikationen.bibliothek.kit.edu/1000007941/246229) (1 January 2027) |

## 5. The closest works on crystals, in detail

### Wang and Yang (2026), "Machine-Checked Triple Correctness of Scientific Simulations"

We read all 95 pages of version 1, main text and appendices, as text extracted from the PDF; of the figures we read only captions and labels. We also read the parts of
their [programme page](https://smu-diga.github.io/formal-in-silico-programme/) that concern rHF. Page numbers are those of the PDF of version 1.

**The version of 22 December 2026.** arXiv still had version 1 on 30 December, but the programme page serves a [PDF of 102 pages](https://smu-diga.github.io/formal-in-silico-programme/assets/paper.pdf) made on 22 December. We searched it for the words on the
Brillouin zone, energies and rHF, and read those passages. What matters here:

- The k-grid is still "not bounded by our three-dimensional certificates" (p. 89), and is still on the list of open obligations (p. 31).
- The interval of claims C29–C33 is unchanged, 2.2e-4 Ha (pp. 14, 26, 52, 64). That the limit over all plane-wave sets is the energy of the continuum model "is proved on paper only (C39, T1)" (p. 64). Version 1 did not say so.
- Their rHF silicon model "turned out to have no gap over the Brillouin zone in floating point" (p. 52). A k-grid bound like ours needs a gap, so it would not apply to that model [ours].
- For the discrete LDA model they now give the energy of silicon, with the Ewald term, per cell: [−7.928721861, −7.928721780] Ha (p. 54), on the fixed 8×8×8 mesh.
- The audit quoted below is qualified: of the 33 runs outside the intervals, 24 are within the programs' own tolerance under one reading of it and 11 under another (p. 59).

**k-grid: not bounded, in their own words.** Appendix R, p. 82: "the error of Brillouin-zone quadrature (Cancès et al., 2020), the k-mesh part of the discretisation, is not bounded
by our three-dimensional certificates, which certify the problem on a fixed mesh." The rest of the paper agrees with this:

- The work list of proof obligations names "Brillouin-zone k-point integration error" (p. 29). Nothing in the paper discharges it.
- Their continuous LDA model still has the same "k quadrature" as the discrete one and "differs from it only by the cutoff" (p. 57).
- In one dimension a supercell energy "equals the k-sampled ground-state energy" (p. 42). That is an identity at a fixed grid, with no step to the infinite crystal.
- Band gaps are bounded over the whole zone, but for the potential found on the fixed 8×8×8 mesh. The effect of refining that mesh, about 1 meV for silicon, is floating point only (p. 58).

**The rHF claims C29–C33.** The paper always cites them as one block and never says what each one states. The claim appears four times:

- Section 3.3, p. 12: "For the reduced Hartree–Fock silicon model the infimum of the discrete energy over all finite plane-wave sets lies in an interval 2.2 · 10⁻⁴ Ha wide (C29–C33)". Table 2, p. 25, repeats it, with level T4.
- Appendix K, p. 50: "the first continuum result is a T4 certificate: for the rHF Si model at 411 plane waves the infimum of the discrete ground-state energy over all finite plane-wave sets lies in
  an interval 2.2 · 10⁻⁴ Ha wide (C29–C33)". T4 is their highest level, a Lean proof that reaches down to the checker that ran.
- Appendix K.2, p. 59: "for reduced Hartree–Fock, which is convex, the continuum limit is certified (C29–C33, T3–T4)". T3 is a Lean proof of the mathematics.

None of these places gives the k-points, the temperature, the value of the energy, or whether it is per cell.

- *Model.* "fcc Si with a model local pseudopotential (not a fitted one), reduced Hartree–Fock at the Γ point and Fermi–Dirac smearing T = 0.01 Ha" (p. 48), certified up to 411 plane waves, a cutoff of about 10 Ha.
- *k-points: Γ only [ours].* Every other result for 411 plane waves is at Γ, and table 13 (p. 92) says "Γ, up to 411 plane waves"; the runs on k-meshes use other sizes.
- *Temperature: zero [ours].* The words are "ground-state energy", and the same model is also certified at zero temperature with 411 plane waves (p. 49).
- *Infimum of what.* Of the "discrete energy", not of a free energy, which the paper names as such elsewhere.
- *Is it the continuum energy?* In one dimension they prove that the infimum over cutoffs "equals the continuum infimum" (p. 41), for a model written in Fourier space. In three dimensions version 1 says "continuum" but states no such theorem
  for the energy; the later version has it on paper. Either way "continuum" means no cutoff, at the same k-points.

**DFTK in their audit.** They ran ABINIT, Quantum ESPRESSO and DFTK 0.8.0 on four discrete problems with "every numerical setting at the program defaults or as in the official tutorials", and "all 33 such runs that gave numbers are outside" (p. 11).
A run counts as outside if any of its plane-wave counts, eigenvalues, gap or energies leaves a very narrow interval, "with no tolerance"; they give no cause specific to DFTK, and with aligned inputs the codes agree with
the certified problem "wherever they converge, apart from energies at the 10⁻⁸ Ha level and below".
This does not affect section 8 of [rhf-local-psp.md](rhf-local-psp.md) [ours]: our runs used DFTK 0.8.2 with stated settings (cutoff 350 Ha, 8³ grid, density change below 1e-10) and a convergence study, and the interval of that note is 5.07e-4 Ry wide.

**They do, we do not:**

- the proofs are checked by a machine, and so is the checker's soundness; ours are paper proofs with one second reading, and ordinary code;
- xc in the local density approximation, for the discrete model;
- small gaps, which are harder than ours, and several materials;
- band gaps over the whole zone for the self-consistent operator of the discrete model: silicon, GaP and AlP; and positive temperature.

Until 31 December this list also had nonlocal pseudopotentials and eight valence electrons per cell. Our argon interval has both. It comes with a gap at every k too, but for the operator of a trial density.

**We do, they do not:**

- the step from a finite k-grid to the infinite crystal;
- a published pseudopotential, with its endless Fourier series, in an energy bound that includes the basis limit;
- the energy interval itself is written down, and its certificate can be inspected. Their code and data are announced for release "upon publication", at https://github.com/SMU-DIGA/formal-in-silico; that address gave "not found" on 28 and 30 December, and on 1 January 2027.

**Fairness** (updated 1 January 2027). Our crystals are easy: wide gaps, no xc, one occupied band per helium atom and four in argon. Both our routes need the gap, and silicon has no indirect gap in this model. The widths, 2.2e-4 Ha for their rHF silicon and 6.7e-9 Ha for our fcc helium,
are for different models and do not rank the methods. For LDA their continuum argument does not close, as they say themselves, and ours would not even
start: it uses the convexity of rHF.

### Bordignon et al. (2025), "Fully guaranteed and computable error bounds on the energy for periodic Kohn–Sham equations with convex density functionals"

**What they prove.** A computable upper bound on how far a computed energy lies above the minimum, for convex models. It covers a finite plane-wave basis and
an unconverged SCF loop at once. The guaranteed version needs a lower bound on the first unoccupied level; in the numerical tests
the variational value stands in for it.

**What they leave out, in their words.** Section 1: "In this first contribution, we do not (yet) account for the error coming from the iterative eigenvalue solver".
Appendix A, first paragraph: "all the integrals on the Brillouin zone appearing in this appendix are replaced by quadrature rules: this
discretization error is not taken into account here." Rounding is not treated.

**They do, we do not:** a method for a class of models, close to what plane-wave codes do; silicon with eight k-points and a molecule; bounds that are very
tight against a reference calculation (bound over error 1.07 for silicon with eight k-points, 1.02 for the hydrogen fluoride molecule).
Their silicon is not plain rHF: section 4.3 says "Silicon behaves as a metallic system in this approximation", so they freeze a converged xc potential into the external one.

**We do, they do not:** k-grid error, rounding, and a proved lower bound for the levels above the occupied one.

They also write in section 1 that "no guaranteed error bounds have been published to our knowledge, apart from the plane-wave discretization of a toy
Gross–Pitaevskii equation in one-dimension". This was their view in 2025, before Wang and Yang (2026).

**Added 1 January 2027.** Their lemma 3.1 and corollary 3.3 are also the core of our gap route: convexity, a linear problem in a trial density, and a residual over a gap. See [the other note](prior-art-gap-route.md#e-the-gap-route).

### Gontier and Lahbabi (2016), on supercells and k-grids in rHF

**What they prove.** For rHF insulators in three dimensions the k-grid error falls exponentially with the grid size. This is the closest work on the part that sets us
apart. The mechanism of our k-grid bound, equation (4) of [rhf-kgrid-3d.md](rhf-kgrid-3d.md), is theirs in another norm, and we should cite it for that. The gap route (31 December 2026) does not use it.

**They do, we do not:** a general theorem for every rHF insulator, with an exponential rate, for energy and density.

**We do, they do not:** a number. We have now read the paper in full. For a linear problem (section 5) every constant has a formula in the size of the potential, the gap and the Fermi level; they call them "very crude". For the self-consistent
problem (section 6) the bound C e^(−αL) holds only from some grid size on. That size comes from a convergence proved in an earlier paper without a rate one could compute, and C depends on the exact self-consistent potential and
its gap, which are not known [ours]. So the theorem gives no number for a given grid. Their numerical section uses ordinary floating point. The gap is a hypothesis there and is proved in ours. Basis and rounding are not treated.

### Liu (2026), one-electron molecules in the whole space

**What it proves.** Interval enclosures of the lowest levels of H₂⁺ and linear H₃²⁺ with the bare Coulomb potential, from a box to all of space, by the
Lehmann–Goerisch method. The author's own statement of precedent is: "To our knowledge no computer-verified (interval-arithmetic) two-sided enclosure of a whole-space
eigenvalue of a Coulomb-singular Schrödinger operator on R3 has been reported."

**It does, we do not:** the true singular potential and the exact Schrödinger equation, so no model error for a one-electron system.
**We do, it does not:** a self-consistent field with more than one electron, and a crystal. Section 11 says that its integrals do not carry over "to an
electron–electron term".

## 6. Further questions on mean-field models

1. **Bounds for total energies.** The rows above. With all constants known, and self-consistency included, we found Wang and Yang (2026) and Bordignon et al. (2025).
   Neither bounds the k-grid error.
2. **k-grid constants.** We found no paper that computes them for a crystal and gets a guaranteed number. Gontier and Lahbabi (2016) have explicit ones for the linear problem. Cancès et al. (2020)
   prove that constants exist.
3. **Computer-assisted proofs and lower bounds.** Rounding is included in Wang and Yang (2026), Liu (2026), Chaykin et al. (2016), and, with the exception in the
   table, Herbst, Levitt and Cancès (2020). Chaykin et al. (2016) say in section 1 that "All rounding errors" are taken into account; their number is a bound for the RDM
   relaxation in a finite set of orbitals, not for the molecule. For helium see table C. Fefferman and
   de la Llave (1986) and Fefferman and Seco used interval arithmetic for questions about atoms and the stability of matter; unread.
4. **Janes and Rendell (2011).** The title is "Placing Rigorous Bounds on Numerical Errors in Hartree–Fock Energy Computations", by Pete P. Janes and Alistair P. Rendell, J. Chem. Theory
   Comput. 7(6), 1631–1639. We have read it in full. It bounds the total energy of closed-shell molecules, exchange included, in a Gaussian basis. Interval arithmetic covers the one- and two-electron
   integrals, the Fock matrix, the nuclear repulsion and the sum (p. 1633); the truncation in the interpolated Gamma function is bounded too, and so can be the effects of integral screening and of single precision.
   *Self-consistency is not covered.* The orbital coefficients come from an ordinary floating-point SCF code, and the interval is for the energy of these coefficients. In their words (p. 1638): "This work does not consider how accurate a solution these
   coefficients are to the SCF problem, or indeed whether the solution represents the true ground state." They announce another publication on both questions.
   *Nothing is said about the basis limit* [ours]: the size of the basis is only a parameter. There are no crystals and no k-points.
   The examples are water clusters with up to 325 basis functions, and alanine, serine and cytosine in the tests of screening, precision and interpolation. In double precision, without screening, the width relative to the energy is 10^−12.6 to 10^−10.5 for the clusters (table 1),
   and the interval code is about 10 to 25 times slower than floats (p. 1635). Their numbers for 10,000 basis functions are extrapolated by regression and are not bounds.
   Baskerville (2026) describes the paper as "interval-arithmetic bounding of rounding errors in basis-set HF", which fits.
5. **Formal verification.** Wang and Yang (2026) is by far the closest. Marques, D'Amico and Pittalis (2026), [arXiv 2611.32370](https://arxiv.org/abs/2611.32370), prove theorems of lattice density
   functional theory in Lean, with no energies (abstract and start of the introduction). We also saw a partly formal proof on the Lieb–Oxford bound, [arXiv 2612.12980](https://arxiv.org/abs/2612.12980),
   and two GitHub repositories with Lean proofs about Hartree–Fock kinetic energies (`CXY-one/hf-kinetic`, `hyperammonemia/hartree-fock-kinetic-witness`), as search hits only. We found nothing in Coq or Isabelle.
   *FormalChem and chemlib* ([FormalChem](https://github.com/FormalChem/FormalChem), [chemlib](https://github.com/FormalChem/chemlib)), two Lean 4 libraries of December 2026. We searched the README files, the API map and change log of chemlib, and the lists of theorems of FormalChem, not the Lean source.
   We found no theorem that bounds the total energy of an atom or molecule with two or more electrons by numbers, and no Temple inequality. For one electron chemlib has the exact levels of hydrogen-like atoms. It also has the self-adjointness of the hydrogen-like Hamiltonian and general variational bounds.
   Numbers for an atom are in a third repository, [FormalChem-Research](https://github.com/FormalChem/FormalChem-Research), with the beryllium paper of table C: the energy of a trial function for Be, below −14.45 Ha, is checked in Lean; that it bounds E(Be) is part of the assumed model. FormalChemLab, described in [prior-art.md](prior-art.md), is a fourth repository of the same GitHub organisation,
   and its README calls it part of "the FormalChem ecosystem": the same project, but separate code, for contracts about experiments.

## 7. The searches

**28 December 2026** (crystals and mean-field models). Papers citing [arXiv 2409.11769](https://arxiv.org/abs/2409.11769) were also looked up on Semantic Scholar: three hits, one unrelated. Wang and Yang (2026) was not among them, so that index
lags. We did not search MathSciNet, zbMATH, Web of Science or theses, nor, on that day, in any language but English.

Web search:

1. guaranteed error bounds total energy Kohn-Sham reduced Hartree-Fock plane-wave discretization a posteriori fully guaranteed
2. Janes Rendell rigorous Hartree-Fock interval arithmetic guaranteed bounds energy 2011
3. computer-assisted proof interval arithmetic Schrödinger operator eigenvalue atoms molecules electronic structure rigorous bounds
4. formal verification quantum chemistry Lean Coq Isabelle Hartree-Fock density functional theory proof assistant
5. FROST certified Hartree-Fock limits helium beryllium rigorous two-sided bounds complete basis set lower bound Baskerville
6. papers citing "Fully guaranteed and computable error bounds on the energy for periodic Kohn-Sham equations with convex density functionals"
7. Brillouin zone sampling error explicit constants guaranteed k-point grid error bound insulator reduced Hartree-Fock computable
8. machine-checked proof Lean density functional theory total energy plane-wave crystal certified interval 2026
9. rigorous lower bounds ground state energy semidefinite programming reduced density matrix rounding errors verified interval Chaykin Jansson Keil
10. computer-assisted proof existence solution Hartree-Fock OR Kohn-Sham OR Thomas-Fermi equations interval arithmetic Newton-Kantorovich periodic
11. computer-assisted proof band gap periodic Schrödinger operator verified eigenvalue enclosure Brillouin zone interval arithmetic crystal
12. Fefferman Seco interval arithmetic atomic ground state energy large Z computer-assisted proof; stability of matter Fefferman de la Llave
13. certified ground state energy helium atom lithium rigorous lower bound interval arithmetic Lehmann-Goerisch Temple rounding errors 2025 2026
14. Lean 4 formalization quantum chemistry Hartree-Fock energy verified Gaussian integrals formal proof exchange-correlation functional exact conditions
15. rigorous computable bound Brillouin zone sampling error total energy per unit cell infinite crystal explicit constants verified numerics
16. "formal-in-silico" SMU-DIGA programme trust ledger reduced Hartree-Fock silicon continuum limit energy interval Lean
17. Janes Rendell "Deterministic global optimization in ab-initio quantum chemistry" interval arithmetic Hartree-Fock guaranteed global minimum abstract
18. certified total energy crystal Hartree-Fock OR Kohn-Sham two-sided bounds complete basis set and thermodynamic limit interval arithmetic 2025 2026 arXiv

A second search service:

19. Janes Rendell "Placing Rigorous Bounds on Numerical Errors in Hartree-Fock Energy Computations" full text pdf thesis ANU
20. Janes thesis Australian National University rigorous error bounds Hartree-Fock interval arithmetic electronic structure pdf open access

Some entries of the table in section 4 (Dusson, Veeraraghavan, Gallistl, Hoang, Cancès) come from the reading for earlier notes: [dft-scoping.md](dft-scoping.md), [rhf-1d.md](rhf-1d.md), [rhf-kgrid-1d.md](rhf-kgrid-1d.md).

**30 December 2026** (all three results). We did not search MathSciNet, zbMATH, Web of Science or catalogues of theses on this day either. The searches in German, Russian and French brought nothing we did not have; one search in each language is little.

Web search:

21. rigorous lower bound hydrogen molecule ground state potential energy curve all internuclear distances proven dissociation energy upper bound
22. Jennings "Lower bounds" potential-energy curves H2 He2++ Proceedings of the Physical Society 1967 rigorous lower bounds intermediate Hamiltonian
23. guaranteed error bound Brillouin zone integration total energy per unit cell reduced Hartree-Fock basis truncation interval arithmetic computer-assisted proof periodic
24. Goerisch Lehmann-Maehly weighted residual interelectronic distance r12 weight lower bound two-electron atom molecule Temple inequality eigenvalue
25. Born-Oppenheimer potential R^2 E(R) concave function of R scaling Coulomb ground state energy convexity in inverse distance lower bound interpolation molecule
26. interval arithmetic verified eigenvalue enclosure hydrogen molecule OR helium atom two-electron Schrödinger operator rigorous computer-assisted bounds ground state energy
27. Rebane inequalities for nonrelativistic total energies potential energy components isoelectronic molecules concavity internuclear distance Optics and Spectroscopy
28. lower bounds potential energy curve hydrogen molecule H2 Miller Jennings Wilson "lower bounds" all internuclear distances upper bound to dissociation energy De
29. Einschließung Eigenwerte Schrödinger-Operator Helium Wasserstoffmolekül untere Schranken Dissertation Lehmann-Goerisch Intervallarithmetik
30. нижние границы энергии молекулы водорода двухэлектронные системы строгая оценка снизу вариационный метод Темпл
31. bornes inférieures rigoureuses énergie molécule d'hydrogène hélium méthode Bazley-Fox Temple thèse encadrement valeurs propres
32. hydrogen molecule Born-Oppenheimer ground state energy computer-assisted proof certified lower bound Temple inequality rational arithmetic 2026 preprint
33. hexagonmath.org hexagon preprint molecule Coulomb Hamiltonian certified energy enclosure two-electron

The second search service, by topic:

34. Jennings 1967; papers of Miller's method; Bazley-Fox bounds for H2 (two searches); Temple bound and variance for H2; Walmsley and Coulson on helium; Gay and Löwdin, 1960s, He and H2
35. rigorous lower bound for the dissociation energy of H2; computer-assisted proof of it
36. Narnhofer and Thirring on convexity; Lieb and Simon on concavity; virial theorem and second derivative; electronic energy concave in the inverse distance
37. McBee, certified electron gas; Janes and Rendell 2013; Maday and Turinici, error bars
38. public collections of problems and AI-assisted proofs (lefttosolve, physics-commons, open-math-agents) for He, H2 and rHF crystals

Later the same day, for the four sources added last (QArena, Hexagon 2612.12124, FormalChem, FormalChem and Hu):

39. FormalChem and Hu beryllium binds at most six electrons Lean ionization
40. qarena chemlower verifier source verifiers/chemlower.py github
41. FormalChemLab github chemistry certificates Lean exact rational
42. FormalChem chemlib Lean Temple inequality helium ground state energy lower bound theorem
43. FormalChem chemlib theorem hydrogen atom ground energy -1/2 Hartree Lean groundEnergy hydrogenic sInf spectrum
44. nonrelativistic ground state energies boron, carbon, oxygen, fluorine, with the expected values

References followed: those of Shelley et al., Goel, Liang ([arXiv 2611.19370](https://arxiv.org/abs/2611.19370), read in part), Hofacker, Lieb and Simon (1977), and Pollak and Martinazzo, as far as they concern the three results.

The searches of 1 January 2027, numbers 45 to 67, are in [prior-art-gap-route.md](prior-art-gap-route.md#6-the-searches).
