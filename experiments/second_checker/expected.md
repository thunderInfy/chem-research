# Our results, for comparison with a second checker

**This file must never be handed to the clean room.** Hand over `SPEC.md`, the files of `cases/` and the large trial files, and nothing else from this
repository. `make_cases.py`, `float_from_spec.py`, `results/`, `attack_gap.md`, `attack_energy.md` and the programs `second_*.py` stay here too.

Labels: *proved* = by our programs, in ball arithmetic; *float* = computed in double precision, proves nothing.
Energies and levels are in Ry, energies per primitive cell. All of it is for reduced Hartree-Fock without exchange and correlation.

## 1. The small cases

All four have 113 waves (|m|² ≤ 20), a density up to |m|² = 400, 16 columns and degrees 2-2-2. They come from crude model densities, so the
trial states are poor and the energy intervals are wide. That is intended.

| file | bytes | sha256 |
|---|---|---|
| `argon-a.xz` | 36 888 | a9e08ac5289eaf2450592aa3e70c130c2a0410bec509447e5aa61caeb7461f2b |
| `argon-b.xz` | 37 912 | 8518a4982c7f840d2fa468af06463899c05365a7bbb1e2f16c86d36933cb0bd6 |
| `diamond-a.xz` | 38 000 | cb9d7773ede6c751d4dd397d6e40d3416745226a611cb867cbb944e25d2d05e2 |
| `diamond-b.xz` | 37 940 | 042db2f2c9a67ee52fe2513d362acf1658d85ffacebfe8fd794b7f89a294d7f3 |

### 1.1 Verdicts

| file | β′ | GAP | ENERGY | label |
|---|---|---|---|---|
| `argon-a.xz` | 0.6 | PROVED, 24 cells | PROVED with ν = 0.4: −63.44685478788289 ≤ E ≤ −4.73144447759763 | proved; `results/argon-a.json` |
| `argon-b.xz` | 1.0 | UNKNOWN, as it must be: GAP is false | not run | the one cell of the mesh that contains X was run, and it fails |
| `diamond-a.xz` | 2.1 | PROVED, 192 cells | PROVED with ν = 2.05: −399.40890339927459 ≤ E ≤ 10.91196374789214 | proved; `results/diamond-a.json` |
| `diamond-b.xz` | 2.45 | UNKNOWN, as it must be: GAP is false | not run | the one cell of the mesh that contains X was run, and it fails |

The gap half of `argon-a` was computed in the run that wrote the record; 28 parts of the energy half, all of the first wedge (17 `grid`, 10 `gauss`, 1 `x`), were
read from an earlier, unfinished run of the same programs, so the verdict ends with "if the parts read from the state directory are right".

**These energy intervals test a program, and say almost nothing about E or about the crystal.** The one of `argon-a` is 59 Ry wide, the one of `diamond-a`
410 Ry. All but 0.46 and 0.52 Ry of that is the residual term 2R/(δ(1 − ε)) of the lower end: 113 waves leave a residual R of 8 and 10 Ry², and δ is only
0.295 and 0.0747 Ry. So "our interval and theirs overlap" is a weak test here. The strong one is the comparison of B0, q, a and the energy of the trial state in 1.4.

With β′ = 2.15 our program does not prove the gap of `diamond-a` on the same mesh, although the floats of 1.3 say that it is true.

### 1.2 Where GAP is false (float)

k in units of 2π/a; basis |m|² ≤ 120, 1411 waves. In exact arithmetic an eigenvalue in a finite basis is an upper bound of λ₅, so a
larger basis cannot repair the claim.

| file | β′ | k | λ₁ … λ₅ | λ₅ − β′ |
|---|---|---|---|---|
| `argon-b.xz` | 1.0 | X = (1, 0, 0) | 0.17511, 0.56511, 0.84256, 0.84256, **0.88677** | −0.113 |
| `diamond-b.xz` | 2.45 | X = (1, 0, 0) | 1.16054, 1.16101, 1.64727, 1.64727, **2.31066** | −0.139 |

A checker that says PROVED for one of these two is wrong.

### 1.3 Levels (float, same basis)

| file | k | λ₄ | λ₅ |
|---|---|---|---|
| `argon-a.xz` | (0, 0, 0) | 0.12789 | 0.76196 |
| | X = (1, 0, 0) | | 0.98141 |
| | W = (1, 1/2, 0) | | 1.04642 |
| | L = (1/2, 1/2, 1/2) | | 1.00529 |
| `diamond-a.xz` | (0, 0, 0) | 1.84635 | 2.29249 |
| | X = (1, 0, 0) | 1.41996 | 2.28822 |
| | W = (1, 1/2, 0) | | 2.68022 |
| | L = (1/2, 1/2, 1/2) | | 2.50907 |

Largest λ₄ of H in the span of the trial orbitals, over 27 points in each wedge (float): 0.2972 for `argon-a`, 2.0125 for `diamond-a`. ν has to be above it.

### 1.4 Energy of the trial state and the numbers of Theorems A and B

ν = 0.4 for `argon-a`, 2.05 for `diamond-a`. *Float* is `float_from_spec.py` with 8 Gauss points in each direction of each wedge; from 7 to 8 points the
energy changes by 5e-9 for `argon-a` and by 9e-7 for `diamond-a`, and B0, q and a change by less than 1e-9 relative. The energy is that of the orthonormalised
trial state, and an upper bound of E up to these errors. *Proved* is the record. R, ε and the two numbers of M are bounds there, so they may only be larger.

| | `argon-a`, float | `argon-a`, proved | `diamond-a`, float | `diamond-a`, proved |
|---|---|---|---|---|
| energy of the trial state | −4.73481915 | | 10.8278256 | |
| its linear part | −13.39636335 | | 9.0769352 | |
| its Hartree part | 8.66154420 | | 1.7508904 | |
| B0 | −5.18418766511 | −5.18418766403645 | 10.44982207283 | 10.44982207282010 |
| q | 1.7926435879e-4 | 0.000179264358786 | 5.1660245980e-3 | 5.16602459799826e-3 |
| a | 0.947976938087 | 0.947976938101 | 0.873808414343 | 0.87380841435999835 |
| R | 7.98725332 | 7.9872958 | 10.0321383 | 10.034205026985 |
| ε | 0.0295 | 0.06971 | 0.1188 | 0.34457 |
| −(largest level of M) | 0.1037 | 0.101348 | 0.03739 | 0.03323 |
| norm of M | 1.0756 | 1.9233 | 1.6008 | 3.28024 |
| δ | | 0.294742 | | 0.0747153 |
| c_K | | 2.4922 | | 3.0417 |
| residual term, lower end only | | 58.260 | | 409.806 |
| frame term, each end | | 0.00074122 | | 0.0517092 |
| density term, upper end only | | 0.45018 | | 0.409726 |
| 2nτ, each end | | 0.0018219 | | 7.0691e-4 |
| 2ne, each end | | 2.4596e-6 | | 1.4317e-8 |
| λ₄ ≤ | | 0.3052578 | | 2.0252848 |

Agreement of the float program with the proved values, as relative differences: for `argon-a` B0 2e-10, q below 1e-14, a 1.5e-11; for `diamond-a` 1e-12 or less for
B0 and q, and 2e-11 for a. So 9 digits or more everywhere. The record prints a of `argon-a` as 0.94798 ± 3.1e-6 only; the 12 digits above are from its field
`exact`. The 1.1e-9 Ry in B0 of `argon-a` do not change from 8 to 10 Gauss points. We think they come from the projectors: the record takes their Taylor
polynomial, whose error costs at most 2ne = 2.5e-6 Ry, and the float program takes them exactly. A test with the second checker (6.3) supports this.
The float program was written from SPEC.md alone, so the conventions there are complete and right for these numbers. (a is the distance of the densities in the
Coulomb norm.)

## 2. The real files

| | argon, coarse | argon, fine | diamond, rehearsal |
|---|---|---|---|
| file | `ar-19-80-864.xz` | `ar-21-130-1286.xz` | `trial-23.xz` |
| waves, columns, degrees | 29 363, 80, 8-6-4 | 39 597, 130, 12-8-6 | 15 665, 110, 12-8-6 |
| β′ | 0.642345 | 0.642345 | 2.2037 |
| ν | 0.576 | 0.576 | 2.12 |
| GAP | PROVED, 24 cells | PROVED, 24 cells | PROVED, 192 cells |
| lower end | −6.14660647043455 | −6.14660530423489 | 9.77916447609320 |
| upper end | −6.14660505768312 | −6.14660529430144 | 9.77916549697901 |
| width | 1.413e-6 | 9.934e-9 | 1.021e-6 |
| λ₄ ≤ | 0.5120312 | 0.5119162 | 2.1184189 |
| gap of the trial operator ≥ | 0.1303138 | 0.1304288 | 0.0852811 |
| B0 | −6.1466052529438 | −6.1466052948262 | 9.7791654431859 |
| R | 6.6486e-8 | 5.80e-10 | 3.8901e-8 |
| q | 4.94037527e-8 | 7.72807281e-11 | 5.71621659e-9 |
| ε | 0.001804 | 8.601e-5 | 0.0012063 |
| m̄ | 1.9704 | 1.9702 | 3.28819 |
| δ | 0.130314 | 0.130429 | 0.0852811 |
| a | 5.1548e-6 | 5.2822e-6 | 1.52781e-5 |
| c_K | 6.8865 | 7.2460 | 7.55964 |
| residual term, lower end only | 1.0222e-6 | 8.8978e-9 | 9.1342e-7 |
| frame term, each end | 1.9504e-7 | 3.0455e-10 | 3.7637e-8 |
| density term, upper end only | 1.7025e-11 | 1.3957e-11 | 1.1803e-10 |
| 2nτ, each end | 1.4757e-12 | 1.4757e-12 | 1.7204e-9 |
| 2ne, each end | 2.0479e-10 | 2.0479e-10 | 1.4317e-8 |

*Proved*, all of it; the exact ends are in the records. A second checker may have other bounds, and then other widths. What must hold: its interval and ours
overlap, because both contain E; and B0 agrees if it uses our ν and the same Theorems. B0, R, q, ε and m̄ depend on ν only through M.

Records: `../gaproute_bands/results/ar-coarse-join.json`, `../gaproute_bands/results/ar-fine-join.json`, `../diamond_energy/record.json`.

| file | sha256 |
|---|---|
| `ar-19-80-864.xz` | f940627a57450dce0c7d0d65557b9acdc06c03194c64c19e1b95d8a421940c3d |
| `ar-21-130-1286.xz` (14 365 880 bytes) | c74d8c36f756eadfe622d8869307542b61831c9b42035edfbf8e38f5cb3d3d71 |
| `trial-23.xz` (about 7 MB) | ed2b0ab71cb0aa73d1fd713cfe978f83e01fc5030a8b2a33fca08d632d4f2ca4 |
| `../diamond_gap/trial.xz` (4416 bytes; the density of diamond alone, GAP only) | 985ce3e1c31cb6953818f9ea8f7ea4280d3bc10d13de56546609d0ba586111a8 |

The three large files are not in git. Check the sha256 before handing one over. The last file has no columns, which SPEC.md does not
describe; hand over `trial-23.xz` in its place, for both tasks.

Other values for argon: GAP is also proved at β′ = 0.662 on 24 cells, and at β′ = 0.642345 and 0.71 on a finer mesh. A blind float program gave
E = −6.146605295 ± 2e-9. Float λ₄ = 0.510385 and λ₅ = 0.774305 at Γ.

Curvature constants (C₂ of Theorem 1 in SPEC.md), proved by our programs and left out of SPEC.md: 1.9124496 for argon, 1.7665430 for diamond.
A wrong sign of one s column of argon gives 2.4715426 (`notes/gap-route-projectors.md`, section 1).

Constants left out of E for argon (float): Ewald −29.2262124246, G → 0 part of the local potential +0.0560197542.

## 3. Where each statement of SPEC.md comes from

Notes are in `notes/`; "PROOFS argon" is `experiments/gaproute_bands/PROOFS.md`, "PROOFS diamond" is `experiments/diamond_energy/PROOFS.md`.

| SPEC.md | source |
|---|---|
| 1, 2.1 to 2.3, the model and the claims | `theorems.md`, definition (C); `gaproute_bands/GAP.md` and README; `diamond_gap/README.md`; the statement printed by each join |
| 1.4, GTH parts and signs | `gap-route-projectors.md` §1; `gap-route-projectors-diamond.md` §1 |
| 2.1, the rounding of v | `potential` in `gaproute_bands/energy.py` and in `diamond_energy/energy.py`; `gaproute_bands/GAP.md` on the class (W) |
| 3, file formats and ranges | our programs |
| 4.1 Lemma 1 | `gap-route.md` §1 |
| 4.2 Lemma 2 | `gap-route.md` §2 |
| 4.3 Proposition 1, Theorems A and B | `gap-route-general.md` §1; `gap-route.md` §3; PROOFS argon §1 |
| 4.4 Proposition 2 | `gap-route-general.md` §1; PROOFS argon §2 |
| 4.5 Proposition 3 | `gap-route-general.md` §3 |
| 4.6 Lemma 6′ | `gap-route-general.md` §3 (the case without projectors: `gap-route.md` §5) |
| 4.7 Lemma 7 | `gap-route-general.md` §3; `gaproute_bands/GAP.md` for the class (W) |
| 4.8 meshes and loss | `gap-route.md` §5; `gap-route-mesh-loss.md` |
| 4.9 Lemma 4 | `gap-route.md` §4 |
| 4.10 Lemma 3 | `gap-route.md` §4; PROOFS argon §7 |
| 4.10 Lemmas D1 and D2 | `gap-route-diamond-symmetry.md` §1 to §3; PROOFS diamond §1 |
| 4.11 Lemma D3 | `gap-route-diamond-symmetry.md` §5 |
| 4.12 Lemma P1 | `gap-route-projectors.md` §1 |
| 4.12 Lemma P1′ | `gap-route-projectors-diamond.md` §1. The count 16i + 8 of the vectors is proved anew in SPEC.md |
| 4.13 Theorem 1 | `gap-route-projectors.md` §2; `gap-route-projectors-diamond.md` §2 |
| 4.14 Theorem 2, Lemma 2T, Theorem 2′ | `gap-route-projectors.md` §3; `gap-route-projectors-diamond.md` §3 |
| 4.14 rounded polynomials | PROOFS argon §3; PROOFS diamond §2 |
| 4.14 images of the wedges | PROOFS argon §7; PROOFS diamond §1 |
| 4.14 points outside B | `gap-route-projectors-diamond.md` §4; the definition of the approximation there is written out in SPEC.md only |
| 4.14 far rows | `gap-route-diamond-symmetry.md` §4 |
| 4.15 | PROOFS argon §8; PROOFS diamond §3. The list of steps and the degrees are written for SPEC.md |

Other letters than in the notes: the sign d or δ(T) of the sine column is (−1)^{|Ns|}; σ of the density step is Sig; τ of Lemma 2 in
`gap-route-projectors.md` is T1 in Lemma 2T; K_2 is a fixed number there (32 for argon, 36 for diamond) and free in SPEC.md.

## 4. Found while writing: text against code

None changes a result. All are in files that this folder does not edit.

1. PROOFS diamond, line 145, says "In argon, where h is a matrix with a negative eigenvalue". `notes/gap-route-projectors.md`, line 20, says h > 0, and
   `root_of_h` in `gaproute_bands/gap_model.py` proves every pivot positive. Only an off-diagonal element is negative. The sentence is wrong.
2. `diamond_energy/README.md`, lines 80 and 145, gives the reach of the projector rows as K_p = 36 · 2π/a. `table` in
   `diamond_energy/columns.py` keeps |G| ≤ 36 bohr⁻¹. The 60 375 rows in PROOFS diamond fit 36 bohr⁻¹ (volume count 60 320), not
   36 · 2π/a = 33.56 bohr⁻¹ (about 48 900). The README has the wrong unit.
3. SPEC.md gives one range for nq, 3 <= nq < 8000, for both claims and both crystals. Our programs differ: the energy half of argon allows nq < 100000, the
   gap halves nq < 8000. Argon needs nq >= 3 because there is no nonzero vector below. No file is affected.
4. The proofs of the curvature theorem and of the Taylor theorem in the projector notes speak of rotating the axes. Their bounds use the lattice only through
   lengths, so they hold. SPEC.md 4.13 and 4.14 say it with the functions rotated.

SPEC.md was repaired after an independent program for GAP had been written from it; its section 6 lists the changes. The version that author had is the file of
commit dbfa7e7 (sha256 b8e35903...b7f44). The factor Omega^(-1/2) that was missing in 4.14 is present in the notes and in our programs: `norm` in
`gaproute_bands/taylor.py`, `scale` in `gaproute_bands/gap_model.py`, and the first factor of the columns in `diamond_energy/columns.py`.
The author of the second checker of ENERGY had a later version (sha256 33d7271f...8736). The wording was repaired again after that; no formula changed.

## 5. The second checker of GAP

`second_gap.py` decides GAP for both crystals. It does not treat ENERGY; section 6 does. The second checker is independent of ours in code, libraries and arithmetic; in the
mathematics only as far as its author rechecked our proofs.

### 5.1 Who wrote it and who attacked it

| | model, effort | when (UTC) | what they had |
|---|---|---|---|
| author | gpt-6.3-astra, high | 2027-01-02, 02:03 to 02:26 | SPEC.md, the seven files of 5.2, NumPy |
| attacker | claude-opus-5-6, medium | 2027-01-02, 02:30 to 03:08 | SPEC.md, `second_gap.py`, five trial files (not the two large ones of argon), NumPy |

Both worked in a clean room, without this repository. Both had the SPEC.md of commit dbfa7e7
(sha256 b8e35903a7d00ff380f5ecff82024e2b2952ffcad2972d2601ceff5c194b7f44), which is older than the one here. That one lacked the factor Ω^(−1/2) in 4.14. The author noticed it and put the factor in. `second_gap.py.clean.json` is the record of
the author's session. The attacker's report is `attack_gap.md`. It found no way to make the program prove a false claim.

### 5.2 The seven runs

Ours: sections 1.1 and 2. Theirs: a rerun on 2027-01-02 of the unchanged file, one thread. (The logs of an earlier rerun were lost, so we ran all
seven again. Verdicts, cells and slacks are those which the author wrote into the head of the program.) The sha256 that the program printed for
each input are those of sections 1 and 2.

| file | β′ | ours | second checker | its smallest slack, Ry | its cells by slack | CPU s | memory, MiB |
|---|---|---|---|---|---|---|---|
| `argon-a.xz` | 3/5 | PROVED, 24 cells | PROVED, 192 cells | 1/20 | all 1/20 | 7.5 | 619 |
| `diamond-a.xz` | 21/10 | PROVED, 192 cells | PROVED, 192 cells | 1/50 | 3 at 1/50, 3 at 1/25, 186 at 1/20 | 5.0 | 654 |
| `argon-b.xz` | 1 | UNKNOWN | UNKNOWN | | | 1.7 | 67 |
| `diamond-b.xz` | 49/20 | UNKNOWN | UNKNOWN | | | 1.8 | 66 |
| `ar-21-130-1286.xz` | 128469/200000 | PROVED, 24 cells | PROVED, 192 cells | 1/20 | all 1/20 | 9.6 | 728 |
| `ar-19-80-864.xz` | 128469/200000 | PROVED, 24 cells | PROVED, 192 cells | 1/20 | all 1/20 | 8.6 | 697 |
| `trial-23.xz` | 22037/10000 | PROVED, 192 cells | PROVED, 192 cells | 1/1000 | 2 at 1/1000, 2 at 1/100, 6 at 1/50, 4 at 1/25, 178 at 1/20 | 6.2 | 755 |

"Slack" is the amount by which a cell is proved above what is needed. The program tries 1/20 first and then smaller values, so 1/20 means "at least 1/20".
The two UNKNOWN come from a quick test at X that the program makes before the proof. `selftest 0` passed.

### 5.3 What these runs do not show, and what the tests add

Seven equal verdicts are weak evidence for the small terms. The attack found two gaps, called F1 and F2 in its report:

- F1. On our inputs the verdict stays the same when one of these is set to zero: C₂, the interpolation constant Lc, the loss for the class (W) and its tail, the
  Taylor error, the sum over the projectors outside the basis, the potential outside the basis. The loss of the completed square is larger and hides them.
- F2. The same holds when the positivity test in `complement` is removed.

`tests/test_second_gap.py` closes both for `argon-a` and `diamond-a`. It computes each bounded quantity directly, from the formulas and without the functions of
the program, and compares. The direct values are floats or ball sums over finite sets, at some points. They are **lower values of the bounded quantities: they can show that
a bound is wrong, and they do not prove that it is right.** The proofs are in the head of `second_gap.py` and in SPEC.md.

| term | `argon-a`: direct | bound | `diamond-a`: direct | bound |
|---|---|---|---|---|
| norm² of Z₀ | 20.9562 | 24.9810 | 19.04568 | 19.04791 |
| norm² of Z₁ | 1.846678 | direct + 8.8e-20 | 0.883269 | 0.883475 |
| norm² of Z₂ | 0.570790 | direct + 5.5e-20 | 0.122888 | 0.122946 |
| C₂ | 1.91245 | 11.246 | 1.76654 | 4.828 |
| Lc, kinetic | 0.0076493 | equal to 15 digits | 0.0169720 | equal to 15 digits |
| (C₂/2)·Lc, projectors | 0.00723 | 0.04301 | 0.02046 | 0.04097 |
| loss for (W), with the tail of the ions | 2.27739182e-4 | 2.27739182e-4 (larger by 6e-14) | 3.462e-7 | 4.225e-7 |
| Taylor error | 6.19e-8 | 3.357e-7 | 1.80e-7 | 6.274e-7 |
| projectors outside the basis | 1.394e-6 | 6.362e-6 | 5.16e-10 | 5.665e-9 |
| potential outside the basis | 3.492e-4 | 6.985e-4 | 2.840e-5 | 5.680e-5 |

The loss for waves outside the FFT box is zero on these two files. It is tested with an artificial potential reaching |m|² = 1300. Every comparison refuses the term when it
is set to zero or to half of the direct value. And with any one of C₂, Lc, the loss, the Taylor error or the two outer terms made large, the program
says UNKNOWN; so each of them does enter the result.

For F2, one column is taken out of the set that `complement` must cover. The inequality is then false: a direct calculation gives a vector with a
negative value (−3.37 and −0.84 for argon, −2.76 and −0.28 for diamond, for two choices of the column). The program refuses it. With the positivity
test removed it accepts.

**Z₁ and Z₂ of argon.** `attack_gap.md` (E5) gives sampled values *above* the bounds, by 1.1e-13 and 2.2e-11, and suspects its finite differences. We repeated
them with exact derivatives in 256-bit ball arithmetic. Both direct values are below the bounds, by 8.8e-20 and 5.5e-20, and for diamond by 2.1e-4 and
5.7e-5. So there is no excess. The bounds for argon are nearly sharp, which is why finite differences seemed to exceed them.

**Our own columns.** The older SPEC.md lacked Ω^(−1/2), so we test that our programs have it. The projector columns of both halves have norm 1 to 1e-12 for argon; for
diamond they differ from 1 by at most 3.5e-10 (float). The difference comes from overlaps with periodic images, for which we have the proved bound 1.16e-7. Dropping the factor from both halves makes the
norms² 253 and 77: the halves still agree with each other, and only the norm test notices.

### 5.4 Not checked

- ENERGY. It has its own second checker (section 6).
- NumPy, OpenBLAS, LAPACK, `g++` and CPython themselves, the machine code, other CPUs, and the effect of fused multiply-add. The program states these assumptions.
- A real failure of `g++` and a real lack of memory. The attack only simulated the exceptions.
- The error terms of the three large files. The direct tests use the two small ones.
- Values of β′ between the largest proved and the smallest refused one in the tables of the attack, and its cases marked "time limit". Its own λ₅ are floats.
- The parts of SPEC.md that the author says they did not audit: everything for ENERGY, the full numerical recipe of Lemma 7, the full eigenvalue test in 4.13, and
  the bounds of 4.14 that `second_gap.py` does not use. The program has its own replacement for Lemma 7.
- A mistake in the mathematics of SPEC.md that both we and the author overlooked would not show in any of this.

## 6. The second checker of ENERGY

`second_energy.py` proves the two ends of ENERGY for both crystals, **if GAP is true** for the same file and β′. `second_gap.py` proves GAP for both files of this
section. The second checker is independent of ours in code, libraries and arithmetic; in the mathematics only as far as its author rechecked our proofs.

### 6.1 Who wrote it and who attacked it

| | model, effort | when (UTC) | what they had |
|---|---|---|---|
| author | gpt-6.3-astra, high | 2027-01-02, 03:09 to 03:25 | SPEC.md, `argon-a.xz`, `diamond-a.xz`, NumPy (not used) |
| attacker | claude-opus-5-6, medium | 2027-01-02, 03:45 to 04:36 | SPEC.md, `second_energy.py`, the four small files, NumPy |

Both worked in a clean room, without this repository and without web search. Both had the SPEC.md with sha256
33d7271fda9235c831548ef9be033d9b6694a9b8fbf628f9d6680e94b26f8736, which is older than the one here; the repairs since then are of wording only.
`second_energy.py.clean.json` is the record of the author's session. The attacker's report is `attack_energy.md`. It found no way to get a false `PROVED IF GAP`.

### 6.2 Both programs at the same β′ and ν

Ours: `results/argon-a.json` and `results/diamond-a.json`. Theirs: runs of the unchanged file on 2027-01-02, one thread,

    python3 second_energy.py argon-a.xz 3/5 --nu 2/5
    python3 second_energy.py diamond-a.xz 21/10 --nu 41/20

| | `argon-a`, ours | `argon-a`, second | `diamond-a`, ours | `diamond-a`, second |
|---|---|---|---|---|
| β′, ν | 3/5, 2/5 | 3/5, 2/5 | 21/10, 41/20 | 21/10, 41/20 |
| verdict | PROVED | PROVED IF GAP | PROVED | PROVED IF GAP |
| lower end | −63.44685478788289 | −63.203319871488295 | −399.40890339927459 | −320.204725798987875 |
| upper end | −4.73144447759763 | −4.731264309207610 | 10.91196374789214 | 10.882388595872207 |
| CPU, s | 217, GAP included; 28 parts read from an earlier run | 51, without GAP | 235, GAP included | 31, without GAP |
| degree of the projector polynomial | 6 | 5 | 8 | 5 |
| **B0** | −5.18418766403645 | −5.1841874662522178 | 10.44982207282010 | 10.4498222493771882 |
| **q** | 0.000179264358786 | 0.0001792643587863861 | 5.16602459799826e-3 | 0.0051660245979982580 |
| **a** | 0.947976938101 | ≤ 0.947976938086750 | 0.87380841435999835 | ≤ 0.873808414342718 |
| R | 7.9872958 | 7.9929722791690208 | 10.034205026985 | 10.0637423974130083 |
| ε ≤ | 0.06971 | 0.066387102550370 | 0.34457 | 0.220103632819534 |
| μ ≥ | 0.101348 | 0.101499117431174 | 0.03323 | 0.034257915503268 |
| m̄ | 1.9233 | 1.461019565033144 | 3.28024 | 1.710593251414926 |
| δ | 0.294742 | 0.295135 | 0.0747153 | 0.078056 |
| c_K | 2.4922 | 2.492234066026769 | 3.0417 | 3.041699197117755 |
| residual term, lower end only | 58.260 | 58.016386837896009 | 409.806 | 330.631707266655168 |
| frame term, each end | 0.00074122 | 0.000561064947189 | 0.0517092 | 0.022661900185351 |
| density term, upper end only | 0.45018 | 0.450177589704539 | 0.409726 | 0.409725564785124 |
| 2nτ, each end | 0.0018219 | 0.001821913608176 | 7.0691e-4 | 0.000006507557856 |
| 2ne, each end | 2.4596e-6 | 0.000362588784704 | 1.4317e-8 | 0.000172373966688 |

**That the intervals overlap is no evidence by itself**: they are 59 and 331 to 410 Ry wide. The agreement of q, a and B0 is evidence. q agrees in all the digits that
we have, a to 2e-11, and B0 to 2.0e-7 and 1.8e-7 Ry (6.3 has the cause). R need not agree: the programs take different matrices X. ε, μ and m̄ are bounds, and each
program bounds them in its own way. The smaller ε and m̄ of the second checker are the reason for most of its narrower interval for diamond.

With its default ν (59/100 and 209/100) the second checker gives [−66.034844447555287, −4.731123224403278] for `argon-a` and
[−372.141439165312272, 10.883337552676523] for `diamond-a`.

For `argon-b.xz` at 3/5 and `diamond-b.xz` at 21/10 it says `UNKNOWN ValueError H3 failed on wedge 0`. Our programs were never run on these two files for ENERGY, so
there is no comparison. We did not run it on the large files.

### 6.3 Why B0 differs by 2e-7: a test with a modified copy

**This is not the clean-room program.** We changed one line, number 481, in a copy:

    DEG=5   ->   DEG=7

This is the degree of the Taylor polynomial of the projectors. The commands were those of 6.2.

| | `argon-a` | `diamond-a` |
|---|---|---|
| B0, exact projectors (float, 1.4) | −5.18418766511 | 10.44982207283 |
| B0, second checker, degree 5 | −5.1841874662522178 | 10.4498222493771882 |
| B0, **modified copy**, degree 7 | −5.1841876653516674 | 10.4498220724835857 |
| e, degree 5 | 0.000045323598088 | 0.000021546745836 |
| e, **modified copy**, degree 7 | 0.000000108891780 | 0.000000067666620 |
| lower end, **modified copy** | −63.110931464399528 | −317.530261425308703 |
| upper end, **modified copy** | −4.731626225776182 | 10.882199256556812 |
| CPU s, **modified copy** | 114 | 65 |

With degree 7 the distance to the float with exact projectors falls from 2e-7 to 2.4e-10 and 3.5e-10. So the degree is the cause. The differences at degree 5 are far
below the 2ne that the program allows for it.

The same test supports our explanation in 1.4 of the 1.1e-9 in our own B0 of `argon-a`: it is an error of the same kind, at degree 6. We did not run our own program with another
degree.

### 6.4 A possible gain for our program

For `diamond-a`, 2nτ is 7.0691e-4 in ours and 6.5076e-6 in theirs, about 109 times smaller. Both bound the sum of the ion potential beyond the last wave of v. We use
the crude count 2(2N^{1/2} + 1)² of the vectors with |m|² = N; the second checker counts them exactly. We recomputed both values in floats from the two counts. The exact phases of the two atoms would give
another factor 2 (3.380e-6). Our program is unchanged. On these files the gain is small beside the other terms.

### 6.5 What the attack found, and what the tests add

- F1. The program's own tests never reach `energy`, `density` or the value of the residual that is used. With the residual term deleted, the lower end for `diamond-a` at the
  default ν is 10.426859, and none of its tests notices. That end is false: our proved upper end for diamond is 9.77916549697901 (section 2). That upper end does
  not need GAP (Theorem B uses only (H2), |M| ≤ m̄ and (H4)); it is conditional on our program `../diamond_energy/energy.py` and the software it uses.
  **Closed by `tests/test_second_energy.py`**: it compares q, the trace, R, the density, a and c_K with a separate evaluation, writes both ends again from Theorems A and B, and
  requires a failure for each deleted term.
- F2. The centre of the Taylor expansion is written three times: `CENTER`, literals in `geometry`, and `rho2`. A test checks that they agree.
- F3. Under `python3 -OO` a correct run ends with UNKNOWN, because the docstring is gone. Safe, but the result is lost.
- F4. An UNKNOWN line can contain text from the input, even `PROVED IF GAP`. So compare the whole line, and look at the exit code.
- F5. Two blemishes of the output: μ, a lower bound, is printed with the format that rounds up; and with a huge ν, UNKNOWN is added to an unfinished line.

F2 to F5 are known and **not repaired**, because the file is not edited. None makes a false claim look proved to a reader of the whole line.

The direct values of the tests are floats, at some points or by quadrature. They can show that a bound is wrong; they do not prove that it is right. The proofs are in
the head of `second_energy.py` and in SPEC.md.

### 6.6 Not checked

- GAP, by this program. It is assumed.
- CPython itself and the decoder of the file, which the program assumes to be right.
- The three large files.
- The parts of SPEC.md that the author says they did not check: GAP, 4.4, 4.6 to 4.8, Lemma P1′, 4.13, Theorem 2′, the sharper form of the Taylor estimate, and the options of 4.14 that the program does
  not use.
- A mistake in the mathematics of SPEC.md that we, the author and the attacker all overlooked.
