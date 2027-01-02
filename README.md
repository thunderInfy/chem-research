# chem-research

This repository holds `chemcert`, programs that check statements about chemistry data and computed energies, with the experiments and notes behind them.
Most answers come with a certificate, a file that a separate checker program verifies in exact or interval arithmetic.
Work in progress; nothing here is peer reviewed.

## What a verdict means

- `VERIFIED`: the claim holds under the listed assumptions. `REFUTED`: it is false under the same assumptions. `UNKNOWN`: neither was proved.
- REFUTED is about the claim as worded. It does not say that a mechanism or a method is wrong. Some programs give an interval and no verdict.
- **[notes/claims.md](notes/claims.md) lists every kind of claim:** what it says, which program decides it, what you have to trust, and who has read the proof.
- [notes/ledger.md](notes/ledger.md) lists what failed, the mistakes we corrected, and what we cannot prove.
- Search and checker read a chemistry file with the same reader, so a misread file goes unnoticed by both. This happened: the reader dropped a reaction that
  starts with a species named SPEC or SPECIES. Repaired on 29 December 2026; the survey and the ignition certificates were checked again, and no verdict changed.

## Run it

You need [uv](https://docs.astral.sh/uv/). The `fetch.py` line downloads the input files into `cache/` and checks their sha256; with file names as arguments, only those. In each pair below, the first
program searches and the second one checks.

```sh
uv run python -I tools/fetch.py
# thermo data: is cp positive, do cp, h and s join at Tmid?
uv run python -m chemcert cache/thermo30.dat --reactions cache/grimech30.dat --out out/gri30.json
uv run python -m chemcert.check out/gri30.json cache/thermo30.dat --reactions cache/grimech30.dat
# explicit reverse rates: does kf/kr agree with any thermo data within a factor 2?
uv run python -m chemcert.balance cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt --range 300 3500 --factor 2 --out out/h2-balance.json
uv run python -m chemcert.balance_check out/h2-balance.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt
# rate constants: do they stay below F times the Lennard-Jones collision rate?
uv run python -m chemcert collision cache/grimech30.dat cache/thermo30.dat cache/transport.dat --range 500 2000 --factor 1 2 10 100 --out out/gri.json
uv run python -m chemcert.collision_check out/gri.json cache/grimech30.dat cache/thermo30.dat cache/transport.dat
```

### Check a total energy

For two helium model crystals, `energy_claim` checks a total energy that someone states with a tolerance. Save this as `claim.json`:

```json
{
  "energy": "-7.76854", "tolerance": "0.001", "unit": "Ry", "per": "primitive cell",
  "terms": {"ewald": "in", "psp_g0": "in"},
  "model": {
    "theory": {"method": "reduced Hartree-Fock", "exchange_correlation": "none", "nuclei": "clamped", "temperature_kelvin": "0", "basis": "complete"},
    "geometry": {"type": "hcp", "a_squared_bohr2": "27.38", "c2_over_a2": "8/3"},
    "potential": {"form": "GTH local", "z": "2", "r_loc_bohr": "0.2", "c1_hartree": "-9.11202340", "c2_hartree": "1.69836797", "nonlocal": "none"},
    "zone": "full"
  },
  "numerics": {"k_grid": [8, 8, 5], "cutoff_hartree": "350"}
}
```

```sh
uv run python -m chemcert.energy_claim claim.json
```

This one is VERIFIED. A mistake smaller than our intervals, 0.51 (fcc) and 0.59 mRy (hcp) per cell, can pass. Other models get no verdict: [notes/energy-claims.md](notes/energy-claims.md).

For the exact nonrelativistic energy of He, Li+, H2 at R = 7/5 bohr or HeH+ at R = 73/50 bohr with fixed nuclei, or of He + H+ -> HeH+ at that distance, `uv run python -m chemcert.molecule_claim claim.json` does the same with another claim file. It proves the interval again in each run: [notes/molecule-claims.md](notes/molecule-claims.md).

## Results

| Topic | Headline, with what it does not say | Notes |
|---|---|---|
| Thermo data | GRI-Mech 3.0, assuming rounding to nearest: for 20 of 53 species no coefficients that round to the printed digits make cp, h and s continuous at Tmid. The largest jump of ln Kc is only 7.3e-6 in size | [gri30-thermo](notes/gri30-thermo.md) |
| Reverse rates | LLNL n-heptane at 1000 K: whatever the thermo data, at least 80 of the 2014 tested entries are off by more than a factor 10. Some authors choose measured rates for both directions on purpose. Making the rates consistent with the file's own thermo data changes the ignition delay of the one mixture we simulated, in floats, by up to 14.3 % | [detailed-balance](notes/detailed-balance.md), [count-survey](notes/count-survey.md), [ignition-delay](notes/ignition-delay.md) |
| Collision limit | GRI-Mech 3.0, 500–2000 K: 1 of 273 forward rates exceeds the Lennard-Jones collision rate, a model and not a law of nature. For a falloff line the claim is about the printed kinf(T), not the rate at a pressure ([correction](notes/survey.md#correction-29-december-2026-falloff-lines)). At a pressure: over 13 mechanisms, 20 of the 29 falloff directions whose printed kinf is above the limit on 500–2000 K are also above it at 1 atm of N2 ([falloff-pressure](notes/falloff-pressure.md#now-certified)) | [collision-limit](notes/collision-limit.md) |
| Survey | All these checks on 13 public mechanisms, with what was not tested; some findings compared with their sources. Line by line: the single directions shown to be above 10 times the Lennard-Jones collision rate, a model, somewhere in 500–2000 K | [survey](notes/survey.md), [author-table](notes/author-table.md), [survey-sources](notes/survey-sources.md) |
| Ignition delay | Of a mechanism as printed, in an ideal reactor, not of the real gas: hydrogen at 1100 K, 1 atm to a relative width of 5.3e-15; stoichiometric methane/air (GRI-Mech 3.0, 1500 K) 1.1002e-3 s at 1 atm and 1.7216e-4 s at 10 atm. The checker was attacked and two holes were repaired. For the hydrogen case one interval, of relative width 3.93e-4, also holds for every mechanism whose forward and backward rates are the printed ones times constant factors within 1 ± 4e-6; measured rates are far less certain than that. Besides us only a language model of another family has read this proof and its checker. It ran the checker on the hydrogen certificate for 4e-6, which passed, and called the theorem correct. It found two conditions that the checker does not test; separate tests check them for our cases ([reading](notes/theorems-kinetics.md#fifth-reading)) | [validated-ignition](notes/validated-ignition.md), [family](notes/ignition-family.md), [attack](notes/attack-moving-frame.md) |
| Against experiments | Not worth a certificate for the two methane cases we looked at: in floats the model is 1.35 % outside the stated uncertainty of a delay, less than the effects it leaves out, and 4 K off in a stirred reactor, inside ±5 K | [measured-delay](notes/measured-delay-scoping.md), [jsr](notes/jsr-scoping.md) |
| Small model solids | Band energies, and total energies without exchange or correlation, for potentials with few Fourier coefficients. In 3D: width 1.3e-8 Ry on a 2×2×2 k-grid; 5.1e-4 Ry over the full zone for a crystal chosen because it is easy | [bands](notes/dft-scoping.md), 1D: [grid](notes/rhf-1d.md), [zone](notes/rhf-kgrid-1d.md), 3D: [grid](notes/rhf-3d.md), [zone](notes/rhf-kgrid-3d.md) |
| fcc helium model | −1.40586310 ≤ E ≤ −1.40535577 Ry per cell, for a model without exchange, correlation and two constants. It is not the energy of solid helium, not to be compared with experiment, and it rests on a log that is not in the repository. DFTK, in floats, gives −1.4058218 Ry, inside the interval | [rhf-local-psp](notes/rhf-local-psp.md) |
| fcc helium model, lower end | E ≥ −1.40582288 Ry per cell, for the same model and only over states with the period of the lattice; 1.08 µRy below the energy in floats, which is no bound. It is not the energy of solid helium. One run computed all 511 orbits itself; its log is not in the repository, so to check it one runs it again (1.4 CPU h). A second model has read the proof and this checker; it found no way to a false bound in a run that computes everything itself. For fcc against hcp see that row | [fcc-lower-strip](notes/fcc-lower-strip.md) |
| hcp helium model | −2.81189987 ≤ E ≤ −2.81131410 Ry per cell of two atoms, with the same limits: not a total energy, not the energy of solid helium, not to be compared with experiment. One run of the checker computed every part of it, and nothing came from a log; its log is not in the repository, so to check it one runs it again (4.3 CPU h). The plane-wave code DFTK, in floats, gives −2.8118584 Ry (estimated error 4e-7), inside the interval. An attack on an earlier run found no false bound but recomputed only 4 of 338 rows. We have computed all 338 again with our own checker, with the same result; nobody else has | [nband-zone, section 11](notes/nband-zone.md#11-the-energy-of-hcp-helium) |
| fcc against hcp helium | In our model hcp lies below fcc by at least 6.230 and at most 41.751 µRy per atom, ion-ion energy included; in floats, 9.25 ± 0.05. It is a statement about this model: no exchange, no correlation, no zero-point motion, ideal c/a, one density. Each of these may be far larger than the difference; we have no estimate for each here. It does not say which structure helium has. It rests on four runs: those of the rows "fcc helium model, lower end" and "hcp helium model", and one explicit upper bound for each crystal. Each of the four computed every result itself; none came from a log. Second models have read the note with its two programs and the two checkers behind the lower number, each with only the files given; [what they did and could not do](notes/ion-ion.md#63-who-has-read-it) | [ion-ion, section 6](notes/ion-ion.md#6-results-31-december-2026), [fcc-hcp-helium](notes/fcc-hcp-helium.md) |
| The two helium models, narrower | By another route, which needs no k-grid, the same two energies lie in narrower intervals: −1.40582179996821 ≤ E(fcc) ≤ −1.40582178656702 Ry per cell, width 1.34e-8, and −2.81185848654409 ≤ E(hcp) ≤ −2.81185843609208 Ry per cell of two atoms, width 5.05e-8. In the model hcp lies below fcc by at least 9.22706 and at most 9.26570 µRy per atom, ion-ion energy included. All limits of the rows above stay: no exchange, no correlation, no zero-point motion, ideal c/a, one density, and it does not say which structure helium has. A language model of another family has read the proof and the programs; no person outside the team has | [gap-route](notes/gap-route.md), [runs](experiments/gaproute/README.md), [Theorem 10](notes/theorems.md#10-the-gap-route-both-crystals-in-narrow-intervals) |
| fcc argon model | −6.14660530423489 ≤ E ≤ −6.14660529430144 Ry per cell, width at most 9.934e-9, for fcc argon at a = 10.04 bohr with the GTH-PADE-q8 pseudopotential (8 valence electrons, nonlocal projectors), in reduced Hartree-Fock: no exchange, no correlation. It is the electronic energy without the Ewald energy and without the G = 0 constant. The run also proves that the operator made from our trial density has a gap of at least 0.1304288 Ry between its fourth and fifth level over all k: the fifth is at least 0.642345 Ry everywhere. That is the gap of this trial operator; we do not show it for a self-consistent minimiser. None of this says anything about real argon. The fine run took 1.78 CPU h; its trial data are not in the repository, so to check it one makes them again. Language models of another family have read the proof and the programs; the fine run has been read by nobody outside the team. One of them also computed E from the definition alone, without our numbers: −6.146605295 ± 2e-9 Ry, an estimate in floats that agrees and proves nothing | [Theorem 11](notes/theorems.md#11-fcc-argon-by-the-gap-route), [runs](experiments/gaproute_bands/README.md), [blind value](experiments/argon_blind/README.md), [route](notes/gap-route-general.md), [projector bounds](notes/gap-route-projectors.md) |
| Levels at one k-point | For the two helium models, at three k-points each: how many levels lie below a gap, and their sum to 2.7e-6 Ry (fcc) and 2.1e-7 Ry (hcp). No energy | [rhf-block-kpoint](notes/rhf-block-kpoint.md), [hcp-helium-kpoint](notes/hcp-helium-kpoint.md) |
| Other crystals | Float estimates only: with the k-grid route H2 crystals, LiH and argon cost too much, mostly because their gaps are small. A bound proven on paper brought argon from an estimated 156 to about 40 CPU-hours there. Another route, without a k-grid, later gave a proven interval for a model of argon (row "fcc argon model"). H2 crystals and LiH have not been tried with it | [screening](notes/crystal-screening.md), [LiH](notes/lih-scoping.md), [argon](notes/nonlocal-scoping.md), [cheaper bound](notes/direct-strip.md), [gap route](notes/gap-route-general.md), [its projector bounds](notes/gap-route-projectors.md) |
| Crystals without a gap | 0.33470478 ≤ E ≤ 0.33574131 Ry per cell, width 1.04 mRy, for a model of sodium: bcc, a = 4.2906 Å, GTH-PADE-q1 pseudopotential, one valence electron, reduced Hartree-Fock without exchange or correlation, and without the ion-ion energy and the G = 0 constant. The whole zone and all plane waves are covered, and no gap is assumed. It says nothing about the metal itself. Only we have read this proof and its programs. Behind it is a distance between the energies of the whole crystal and of a k-grid, for metals and overlapping bands too, without exchange or correlation. The two ends are 11.19/L² Ry apart for a model of silicon and 1.40/L² Ry for one of sodium on an L×L×L grid, with constants proved by a program in exact fractions. For silicon there are only floats in small bases, which bound nothing. Another model attacked the note about that distance and found wrong sentences around the proofs, now repaired; nobody else has read the repairs | [no-gap-sodium](notes/no-gap-sodium.md), [runs](experiments/nogap_sodium/README.md), [no-gap-route](notes/no-gap-route.md), [no-gap-curvature](notes/no-gap-curvature.md) |
| Helium atom | −2.903759580 ≤ E ≤ −2.903724105 Ha for a fixed point nucleus without relativity. These two effects shift the measured value by about 0.15 mHa, so it is not inside. Shelley, Yang and Tartakovsky (2026) report an interval about 120 times narrower, −2.903724674 < E < −2.903724372 Ha, so this row is a test of our checker and not a new result | [two-electron-helium](notes/two-electron-helium.md), [scoping, also H2](notes/two-electron-scoping.md) |
| H2+, H2 | H2+: two lowest levels at R = 7/5 bohr, about −1.284269242343 and −0.61207998 Ha, to 5e-13 and 9e-10, for fixed nuclei, without their repulsion and without relativity. H2: −1.174517191 ≤ E ≤ −1.174475425 Ha for the ground state at the same R, the protons' repulsion included, for fixed point nuclei without relativity. This one distance gives no dissociation or reaction energy | [h2plus-exact](notes/h2plus-exact.md), [h2-exact](notes/h2-exact.md), [H2 integrals](notes/h2-integrals.md) |
| Well depth of H2 | 0.174473699 ≤ D_e ≤ 0.174564753 Ha, D_e = −1 − the lowest energy over all distances R > 0, for fixed point nuclei without relativity. This is not D_0, which contains the zero-point motion, and not a measured number. Every distance where the energy is lowest lies in 1.3867 ≤ R ≤ 1.4150 bohr; we do not show that there is only one, and this is no measured bond length. A language model of another family tried once to refute this interval for R, from the bounds as given: it stood, but some sentences around it were false or too strong; they are corrected, and only we have read the corrections. The same model has read the other proofs, and in a second reading the program with an earlier, shorter list of distances: no false bound, but one flaw in how the report names its files, now repaired. No person outside the team has read any of this | [h2-well-depth](notes/h2-well-depth.md), [h2-bond-length](notes/h2-bond-length.md) |
| HeH2+, HeH+ | HeH2+: two lowest levels at R = 73/50 bohr, about −2.7153832 and −1.38864053 Ha, to 1.8e-7 and 4.4e-8, for fixed point nuclei, without their repulsion and without relativity. HeH+: −2.979001498 ≤ E ≤ −2.978704196 Ha for the ground state at the same R, the repulsion of the nuclei included, and with the helium atom above −0.075277393 ≤ E(HeH+) − E(He) ≤ −0.074944616 Ha for He + H+ → HeH+. This is not the measured proton affinity: one distance, no zero-point energy, no motion of the nuclei | [heh2plus-exact](notes/heh2plus-exact.md), [hehp-exact](notes/hehp-exact.md), [hehp-scoping](notes/hehp-scoping.md) |

Each headline result on molecules and crystals as one mathematical statement, with what it rests on: [theorems](notes/theorems.md).
The same for detailed balance, collision limits and ignition delays: [theorems in kinetics](notes/theorems-kinetics.md).

None of the crystal numbers is the energy of a real material. On a fixed k-grid nothing is said about the error of the grid.

## Merge check

`python3 -I tools/check.py` is the merge check, run locally and on CI. It runs the tests with the locked dependencies.
CI runs `tools/fetch.py` first. Tests whose downloaded file is missing are skipped and listed with the reason, so a
download failure does not fail the build. A file with the wrong sha256 is never used: it is set aside as
`NAME.unverified`.

After any change to a checker or reader in `src/chemcert`, before the merge, also run `uv run python tools/recheck.py --all`
(`--quick` while working). It repeats the published runs and compares them with the numbers in the notes. CI does not run it,
because it is too slow.
