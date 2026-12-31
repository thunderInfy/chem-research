# fcc against hcp helium in our model, in floats

> **Added 31 December 2026: what happened after the go. In our model hcp helium lies below fcc helium by at least 6.230373 µRy per atom [certified].**
> It is a statement about this model: no exchange, no correlation, no zero-point motion, ideal c/a, one density. Each of these may be far larger than the difference; we have no estimate for each here. It does not say which structure helium has.
> The number of electrons is fixed only in the mean over k. So each of the two lower ends needs one number μ, the same for all k, with exactly N levels of H_k below it (N = 1 for fcc, 2 for hcp). That is a hypothesis, and a program checks it; the upper ends do not need it ([theorems.md](theorems.md), "One μ for all k").
> "Certified" means accepted by our checkers, given their assumptions. Second models have read the fcc lower checker, the explicit upper checker, and [ion-ion.md](ion-ion.md) with its two programs, each with only the files given. None found a way to a false bound in a fresh run. Two found defects in how old log rows are reused; both checkers are repaired. The runs behind the two lower ends were made again, and no result that `decide.py` uses comes from a log. A reading is not an independent implementation ([ion-ion.md, section 6.3](ion-ion.md#63-who-has-read-it)).
>
> - fcc, lower end, on 26³ as planned: E_fcc ≥ −1.4058228752 Ry ([fcc-lower-strip.md](fcc-lower-strip.md)).
> - hcp, upper end: the run on 18×18×12 planned below is not needed. The bound we have on 21×21×13, E_hcp/2 ≤ −1.4059272965 Ry ([explicit-trial-state.md](explicit-trial-state.md)), already suffices.
> - ion-ion: the 98.191 µRy below is now enclosed, 98.19101494 µRy ([ion-ion.md](ion-ion.md)).
> - So the electrons put hcp at least 104.4213 µRy lower and the ions 98.1910 µRy higher. `experiments/fcchcp/decide.py` forms the difference and says VERIFIED.
> - Other side: hcp is lower by at most 41.750602 µRy. The float value below, 9.25 ± 0.05, lies between the two.
>
> **A second derivation of d > 0, up to rounding.** Here d = e(fcc) − e(hcp). A model of another family (gpt-6.3-astra) got only the statement of the model, without our answer, method, programs or notes, and derived and computed its own bounds: d in [9.2399, 9.2423] µRy per atom, its estimate 9.24100. This lies inside our certified interval. Its proofs are on paper and its numbers are ordinary floating point with no rounding error enclosed, so its interval is not on the footing of ours, although it is far narrower.
> The routes differ after the first step, convexity at a fixed density: it takes trial orbitals that are polynomials in k, integrates them exactly over the zone and bounds their error by the residual; we compare grids with the zone through a strip in complex k. It shares with ours the model as stated, so an error in the model itself would show in neither. Its proofs have had two readings, one by us and one by a separate Claude session. That session found nine of ten steps sound and one gap, which can be repaired without changing a number; it did not recompute the energies and residuals behind the narrow interval ([what it did](../experiments/fcchcp_blind/README.md#a-reading-of-its-proofs)). No person outside the team has read them. Record, rerun and a sampled comparison with plane waves of our own: [`experiments/fcchcp_blind`](../experiments/fcchcp_blind/README.md).
>
> **A narrower interval with rounding included.** The route of that second derivation, with every constant and every rounding error enclosed by a checker of ours, gives d in [9.22706, 9.26570] µRy per atom: hcp is lower ([Theorem 10](theorems.md#10-the-gap-route-both-crystals-in-narrow-intervals), proof in [gap-route.md](gap-route.md)). It is a second proof of the sign: it shares the model as stated and the ion-ion energy with the first, and no program for the electrons.
> An attack in a clean room found the proof sound and the first version of the checker not: it could accept a file without the symmetry of the crystal, and did when we tried. It is repaired, both crystals were checked again, and the exact lower ends did not change; the upper ends moved by 1.1e-15 Ry. The repaired programs have had two readings, both by the team that wrote them, one of the changes and one in full; neither found an error. A model of another family then tested them with 53 runs: no false interval, each of (H1) to (H4) violated on purpose and refused, both full certificates run again with the same decimals. It also wrote the potential and the Coulomb factors from definition (C) without our code; they agree at the 12 reciprocal vectors compared, and so does the energy of one trial state per crystal. It did not compute the ground energies or check the proofs, the ion energies or d. All this was before two refusals were added, which change no number. No person outside the team has read the proof or the programs ([the attack](../experiments/gaproute/README.md#the-attack), [who has read what](../experiments/gaproute/README.md#who-has-read-what)).
>
> The rest of this note is as it was before those runs. Where it says that nothing is certified, that no checker exists or that the certified ends cannot decide, it is out of date.

**Δ = E_hcp/2 − E_fcc = −9.25 ± 0.05 µRy per atom, so hcp is lower in this model [estimate].** Nothing here is certified. The sum of two larger parts of opposite sign decides:
the ion-ion energy puts hcp 98.191 µRy higher, the electronic energy puts it 107.44 µRy lower.

*What this is not.* It is a statement about reduced Hartree-Fock (no exchange, no correlation) with a local pseudopotential, fixed nuclei without zero-point motion, ideal c/a and one density
(101.306 bohr³ per atom). Each of these may be far larger than the difference; we have no estimate for each here. It says nothing about which structure real helium takes.

**Go for certified runs, by the rule fixed before the work.** Only U_hcp/2 − E_hcp/2 and E_fcc − L_fcc count. With hcp on 18×18×12 (upper end) and fcc on 26³ (lower end) their sum is about
4.8 µRy against 9.2, for about 6.8 CPU h of the 12 allowed [estimate]. The certified ends we have cannot decide: the fcc lower end alone is 41 µRy below the energy.
No checker exists yet for either of the two ends, and the CPU hours rest on scaled and partly guessed times per orbit (section 5).

Labels: [tested] is a float comparison of two computations, [estimate] a float number that nothing certifies, [certified] was accepted by a checker elsewhere. Ry and bohr. Energies are per atom unless we say per cell.

## 1. Conventions: the same in both code paths [tested]

[`conventions.py`](../experiments/fcchcp/conventions.py), output in [`conventions.json`](../experiments/fcchcp/results/conventions.json).

| what | how checked | result |
|---|---|---|
| pseudopotential | V_G Ω / S_G, the transform of one atom, at every wave with \|S_G\| > 0.4 in all three cells, against the formula in the frozen `rhfpsp/estimate.py` | largest difference 7e-15 Ry bohr³ |
| G = 0 | V_0 in each cell and in the frozen path | 0 everywhere. The constant left out, Σ(V + 2Z/r) at G → 0, is −0.000136793 Ry per atom in both of the DFTK records, so it cancels in Δ |
| electrons | ρ_0 per atom | 2 in all cells |
| Hartree factor, units | κ Ω_atom / 8π. The frozen fcc path counts \|G\|² in (2π/a)², its κ is converted | 1 in all, to 2e-16 |
| volume per atom | Ω/N | 101.306 bohr³, to 1e-13 |
| one level | lowest level at Γ, 100 Ry, frozen path against ours, same start density | difference 7e-16 Ry |
| energy against a code that is not ours | DFTK records in `experiments/rhfpsp/dftk` and `experiments/rhfnband/dftk`, same mesh and cutoff (300 Ry) | fcc 4×4×4: 9e-5 µRy; hcp 4×4×3: 1e-5 µRy |

## 2. Ion-ion energy

[`ion.py`](../experiments/fcchcp/ion.py), output in [`ion.json`](../experiments/fcchcp/results/ion.json). Two methods without Ewald's split:

- *Smooth direct sum.* Z² [Σ_{R≠0} f(R/S)/R − (4π/Ω)∫ r f(r/S) dr], with f smooth, 1 near 0 and 0 from r = S on. The integral removes the neutralising background, and for a smooth f the rest falls faster than any power of 1/S.
- *Plane by plane,* for the difference only. Two layers at distance nD interact through Σ_g e^{−gnD}/g with a phase from their stacking. The sum over n converges exponentially.

| | fcc, Ry | hcp, Ry | hcp − fcc, µRy |
|---|---|---|---|
| direct sum, S = 200 bohr | | | 98.18214 |
| direct sum, S = 240 | | | 98.18906 |
| direct sum, S = 300 | −2.478303823813 | −2.478205632860 | 98.19095 |
| plane by plane | | | 98.19101494 |
| published constants | −2.478303823845 | −2.478205632830 | 98.19101541 |
| our Ewald sums | −2.4783038238 | −2.4782056328 | 98.191 |

The methods agree to 1e-4 µRy, a hundred times better than asked [tested].

*Published constants.* D. A. Baiko, A. Yu. Potekhin and D. G. Yakovlev, "Thermodynamic functions of harmonic Coulomb crystals", Phys. Rev. E 64, 057402 (2001), table 1, read on 30 December 2026 in
[arXiv:physics/0109018](https://arxiv.org/abs/physics/0109018): −0.895 873 615 195 (fcc) and −0.895 838 120 459 (hcp) in Z²/r_s Hartree. Doubled they are the −1.79174723 and −1.79167624 Ry that we had quoted from memory.

## 3. Electronic energy

[`crystal.py`](../experiments/fcchcp/crystal.py), every run in [`crystal.json`](../experiments/fcchcp/results/crystal.json).

**Cells.** hcp has layers AB (N = 2), fcc3 is fcc in a hexagonal cell with layers ABC (N = 3), fcc1 is the primitive fcc cell.
With the mesh (m, m, 3j) for hcp and (m, m, 2j) for fcc3, both containing Γ, the points k + G of the two crystals are **the same set**, not only of the same spacing: along c, hcp has the multiples of 2π/(2D·3j) and fcc3 those of 2π/(3D·2j), D the distance
of the layers [tested on a small mesh]. So the jumps that a sharp cutoff makes are largely common. At 100 Ry the energies move by up to 34 µRy between meshes and the difference by 1.0.

**Density.** Self-consistent for each crystal, mesh and cutoff. With ρ\* in the potential and ρ_out from the levels, E_low = 2⟨Σλ⟩ − ½D(ρ\*, ρ\*) and the energy of the mesh lies between E_low and E_low + ½D(ρ_out − ρ\*). That last term is at most 0.001 µRy in every run.

| cutoff, Ry | fcc3 mesh | hcp mesh | fcc, Ry | hcp, Ry | hcp − fcc, µRy |
|---|---|---|---|---|---|
| 100 | 4×4×2 | 4×4×3 | −1.3819208816 | −1.3820289690 | −108.087 |
| 100 | 6×6×4 | 6×6×6 | −1.3819054709 | −1.3820130184 | −107.548 |
| 100 | 8×8×6 | 8×8×9 | −1.3819399090 | −1.3820469584 | −107.049 |
| 100 | 10×10×6 | 10×10×9 | −1.3819297860 | −1.3820368607 | −107.075 |
| 100 | 12×12×8 | 12×12×12 | −1.3819240754 | −1.3820312534 | −107.178 |
| 300 | 4×4×2 | 4×4×3 | −1.4057052602 | −1.4058131543 | −107.894 |
| 300 | 6×6×4 | 6×6×6 | −1.4057173568 | −1.4058247985 | −107.442 |
| **300** | **8×8×6** | **8×8×9** | −1.4057173789 | −1.4058248160 | **−107.437** |
| 600 | 4×4×2 | 4×4×3 | −1.4058096419 | −1.4059175309 | −107.889 |
| 600 | 6×6×4 | 6×6×6 | −1.4058216603 | −1.4059290965 | −107.436 |

**The hexagonal cell is fcc [tested].**

- The three lowest levels of fcc3 at one k are the lowest level of fcc1 at the three k it folds together, at the same cutoff. They agree to 1e-9 Ry in [`test_fcchcp.py`](../tests/test_fcchcp.py). With one layer at a wrong height they differ by more than 1e-4 Ry, so the test can fail.
- Self-consistent at 300 Ry: fcc1 on 8×8×8 gives −1.4057173671, fcc3 on 8×8×6 −1.4057173789, 0.012 µRy apart. These two meshes are not the same set of points.

**Against DFTK, at 700 Ry.** Its energies −1.4059291950 (hcp, 8×8×5) and −1.4058217645 (fcc, 8×8×8) differ by −107.430 µRy. Its meshes were not matched, so this is a check and not the better number.

## 4. Δ and its uncertainty [estimate]

Δ = 98.191 − 107.437 = **−9.25 µRy per atom.**

| part | µRy | from |
|---|---|---|
| k-mesh | 0.03 | the last step at 300 Ry is 0.005. Six times that, since at 4 → 6 it was 0.45 and the steps need not shrink evenly |
| cutoff | 0.02 | from 300 to 600 Ry the difference moves by 0.005 at 4×4 and by 0.006 at 6×6. We take about three times that |
| density | 0.002 | ½D(ρ_out − ρ\*), both crystals |
| ion-ion | 0.0001 | section 2 |
| **sum** | **0.05** | added, not in squares |

The sum is our judgement from the spread of the runs, not a bound. The earlier −9 came from meshes that were not matched and stands.

*The 100 Ry rows scatter by 0.5 µRy between 6×6 and 12×12.* That is the sharp cutoff, not the mesh: at 300 Ry the same step 6 → 8 is a hundred times smaller. We do not use them for the uncertainty of the mesh.

## 5. What a certificate needs

[`losses.py`](../experiments/fcchcp/losses.py), output in [`losses.json`](../experiments/fcchcp/results/losses.json) and [`strip-hcp.json`](../experiments/fcchcp/results/strip-hcp.json). hcp is lower, so the claim is U_hcp/2 + I_hcp < L_fcc + I_fcc with I the ion-ion energies.
All errors below are float estimates per atom, in µRy.

- *Upper end, U − E:* the explicit trial state of order 1 ([`explicit-trial-state.md`](explicit-trial-state.md), eq. (8)): 4th order + density + finite cutoff of the trial vectors. It falls like m⁻⁴. The moments scale exactly with the grid, so runs on small meshes give every row.
- *Lower end, E − L:* 2A_f with the direct strip + the enclosure of the levels. It falls exponentially. The tail 2Nτ is below 1e-5 at R = 42 for both crystals (τ = 8e-13 and 1.0e-12 Ry), and the density mismatch below 1e-3 at the certified cutoffs.
- *Levels.* Only 2⟨u − l⟩ is known: 1.11 (fcc, 600 Ry) and 0.4 per cell (hcp, 700 Ry). We charge all of it to each side, which is too much for both.

**fcc**

| m | orbits | 4th order | density | levels | **U − E** | CPU h | 2A_f | levels | **E − L** | CPU h |
|---|---|---|---|---|---|---|---|---|---|---|
| 18 | 195 | 3.58 | 0.68 | 1.11 | 5.4 | 0.60 | 215 | 1.11 | 217 | 0.49 |
| 20 | 256 | 2.35 | 0.44 | 1.11 | 3.9 | 0.78 | 30.2 | 1.11 | 31.3 | 0.64 |
| 22 | 328 | 1.60 | 0.30 | 1.11 | 3.0 | 1.00 | 4.22 | 1.11 | 5.3 | 0.82 |
| 24 | 413 | 1.13 | 0.21 | 1.11 | 2.5 | 1.26 | 0.59 | 1.11 | 1.7 | 1.03 |
| **26** | 511 | 0.82 | 0.15 | 1.11 | 2.1 | 1.56 | 0.08 | 1.11 | **1.2** | **1.28** |
| 28 | 624 | 0.61 | 0.12 | 1.11 | 1.8 | 1.91 | 0.01 | 1.11 | 1.1 | 1.56 |
| 30 | 752 | 0.46 | 0.09 | 1.11 | 1.7 | 2.30 | 0.002 | 1.11 | 1.1 | 1.88 |

**hcp**

| grid | orbits | 4th order | density | levels | **U − E** | CPU h | 2A_f | levels | **E − L** | CPU h |
|---|---|---|---|---|---|---|---|---|---|---|
| 15×15×9 | 135 | 6.40 | 1.41 | 0.2 | 8.0 | 2.9 | 6080 | 0.2 | 6080 | 2.4 |
| 18×18×11 | 222 | 3.02 | 0.70 | 0.2 | 3.9 | 4.8 | 255 | 0.2 | 256 | 3.9 |
| **18×18×12** | 259 | 2.73 | 0.64 | 0.2 | **3.6** | **5.5** | 173 | 0.2 | 173 | 4.5 |
| 20×20×12 | 308 | 2.03 | 0.49 | 0.2 | 2.7 | 6.6 | 37.2 | 0.2 | 37.4 | 5.4 |
| 21×21×13 | 336 | 1.60 | 0.40 | 0.2 | 2.2 | 7.2 | 11.3 | 0.2 | 11.5 | 5.9 |
| 22×22×14 | 416 | 1.29 | 0.34 | 0.2 | 1.8 | 8.9 | 3.44 | 0.2 | 3.6 | 7.3 |
| 24×24×15 | 488 | 0.93 | 0.26 | 0.2 | 1.4 | 10.4 | 0.48 | 0.2 | 0.7 | 8.5 |
| 26×26×16 | 630 | 0.69 | 0.21 | 0.2 | 1.1 | 13.5 | 0.07 | 0.2 | 0.3 | 11.0 |
| 30×30×18 | 910 | 0.40 | 0.14 | 0.2 | 0.7 | 19.5 | 0.001 | 0.2 | 0.2 | 15.9 |

The hcp strip comes from the k-points of a 4×4×3 mesh, those `rhfstrip` adds, and five corners and edges, 17 in all. It is 0.197 per bohr at h = 0, as in [`direct-strip.md`](direct-strip.md). No finer grid was tested at all of its orbits.
The density column for hcp uses the 300 Ry mismatch and a c_w without the zeros that symmetry forces, both of which make it too large.

**The two that count, U_hcp with L_fcc**

| hcp grid | fcc grid | sum, µRy | CPU h |
|---|---|---|---|
| 15×15×9 | 24³ | 9.7 | 3.9 |
| 18×18×11 | 24³ | 5.6 | 5.8 |
| **18×18×12** | **26³** | **4.8** | **6.8** |
| 21×21×13 | 26³ | 3.4 | 8.5 |
| 24×24×15 | 26³ | 2.6 | 11.7 |
| 18×18×12 | the certified lower end | 45 | 5.5 |

With the sign the other way round, U_fcc with L_hcp, the cheapest sum below 9.2 is 8.8 for 7.4 CPU h, and 3.7 costs 9.5.

**CPU time per orbit.** Measured: 6.7 s for the frozen fcc checker and 47 s for the hcp one. From these we take 9 and 11 s (fcc, lower and upper end) and 63 and 77 s (hcp). The additions for R = 42 and for the trial vectors are guesses, for hcp scaled from fcc.

**How far the go can be wrong.**

- *Time.* 1.5 times the CPU time per orbit makes 18×18×12 with 26³ cost 10.2 h, still allowed. Twice makes it 13.6; then 18×18×11 with 24³ costs 11.6, sum 5.6.
- *Strip.* 2A_f grows by about 7 for each step of 2 in m. If the true strip at 26³ is one step worse the sum is 5.3, two steps worse 8.9, which leaves almost nothing.
- *Estimate of U.* The 4th order + density for hcp could be 2.3 times larger before 18×18×12 with 26³ fails.
- *Not in the CPU hours:* writing and attacking the two checkers, making the trial vectors, and an enclosure of the ion-ion difference, which is a short computation.

## 6. Reading by the rule

|Δ| − uncertainty = 9.20 µRy. The two errors that count add up to 4.8 at 6.8 CPU h, and to 2.6 at 11.7. Both are below, within 12 CPU h: **GO**.

We suggest starting with the direct strip in balls for fcc at 26³, about 1.3 CPU h: if L_fcc does not come within 2 µRy of the energy, stop there. Then the order-1 upper end for hcp on 18×18×12.
If the errors come out as estimated, a certificate would prove that hcp is lower *in this model* by at least about 4 µRy per atom. That says nothing about helium.

## 7. Runs

Versions: Python 3.12, numpy 2.5.5, scipy 1.18.1, python-flint 0.9.0, uv 0.13.4. One process, one thread, nice 10, on a shared machine with 4 cores.

| command | CPU | peak memory |
|---|---|---|
| `uv run experiments/fcchcp/ion.py` | 0.9 s | 35 MB |
| `uv run experiments/fcchcp/crystal.py "fcc3 8 8 6 300, hcp 8 8 9 300"` | 103 s and 58 s, started from the 6×6 densities | 224 MB |
| `uv run experiments/fcchcp/crystal.py "<cell> <mesh> <cutoff>, ..."`, all runs of section 3 | 17 min in total | 510 MB |
| `uv run experiments/fcchcp/conventions.py` | 1.5 s | 100 MB |
| `uv run experiments/fcchcp/losses.py strip` | 70 s (135 s in an earlier run under more load) | 350 MB |
| `uv run experiments/fcchcp/losses.py table` | 0.2 s | 30 MB |

`crystal.json` has CPU time and peak memory of each run. Densities are kept in `cache/`, and a stopped run goes on from the last finished one. `losses.py table` reads `experiments/explicit/results/`, and `conventions.py` the two DFTK records.
