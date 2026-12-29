# chem-research

Computational chemistry research: methods, software, numerical analysis and papers.
Work in progress; nothing here is peer reviewed.

## chemcert

`chemcert` reads a CHEMKIN NASA-7 thermo file and decides, for each species, the claims below. Each verdict comes with
a certificate that a separate program re-checks against the input file.

| Claim | Question |
|---|---|
| `compatible with continuity` | Do any coefficients that round to the printed digits make cp, h and s all continuous at Tmid? |
| `g/RT-jump` | How large is the jump of g/RT at Tmid with the printed coefficients? (an interval that contains it) |
| `cp/R>0` | Is cp/R positive on the whole stated temperature range? |
| `cp/R>=5/2 as printed` | Gas species only: is cp/R at least 5/2 on the whole range? |
| `compatible with cp/R>=5/2` | The same, but do any coefficients that round to the printed digits satisfy it? |
| `ln-Kc-jumps` | With a reaction file: the jump of ln Kc at Tmid for each reversible reaction without its own `REV` rate. |

### What a verdict means

- `VERIFIED`: the claim holds under the printed assumptions, and the checker accepted the certificate.
- `REFUTED`: the claim is false under the same assumptions, and the checker accepted the certificate.
- `UNKNOWN`: neither was proved. A reason is given.

The two `compatible with ...` claims are about the rounding intervals, not the printed numbers. `VERIFIED` there means
that some coefficients that round to the printed digits have the property; the printed polynomial itself may not.
The two do not combine: for a species compatible with continuity and compatible with cp/R >= 5/2, we have not shown that
one set of coefficients does both.

No tolerance decides a verdict. `REFUTED` for `compatible with continuity` means that the file is inconsistent with
its own digits. It does not mean that the jump is large enough to matter: for that, give your own limit with
`--threshold`, which is compared with the g/RT and ln Kc jumps. There is no default limit.

### Assumptions

Each certificate lists its own. The main ones:

- Tmid and the range limits are exact as printed.
- Coefficients were rounded to nearest (`--rounding truncate` assumes truncation instead).
- A zero printed with an exponent (`0.00000000E+00`) is exactly zero. Refutations of the two `compatible with ...`
  claims are repeated with such zeros treated as rounded ("wide zeros"). The table marks a verdict "flips with wide
  zeros" when the search then finds no refutation. **The checker does not verify that none exists.** If the certificate
  does contain a wide-zeros refutation, the checker verifies it.
- Cantera YAML files can be read, but they drop trailing zeros, so the number of printed digits is unreliable. The
  certificates say so. Use the original CHEMKIN file for the continuity claim.

### What you have to trust

- `src/chemcert/check.py`, the checker. It does not import the search code, scipy or Cantera.
- `src/chemcert/reader.py`, the file reader (and `yaml_reader.py` for YAML). **The checker uses the same reader as the
  search, so a misread file would go unnoticed by both.** We compared its values with Cantera's own conversion of
  GRI-Mech 3.0 and found no difference.
- Python's integers and fractions, and python-flint's ball arithmetic (used only for ln Tmid).

`search.py`, which finds the certificates, does not need to be trusted.

### How to run

You need [uv](https://docs.astral.sh/uv/).

```sh
# download the input files into cache/ and check their sha256
uv run python -I tools/fetch.py
# print the table for GRI-Mech 3.0 and write the certificates
uv run python -m chemcert cache/thermo30.dat --reactions cache/grimech30.dat --out out/gri30.json
# check the certificates
uv run python -m chemcert.check out/gri30.json cache/thermo30.dat --reactions cache/grimech30.dat
```

Results: [notes/gri30-thermo.md](notes/gri30-thermo.md).

### Detailed balance of explicit reverse rates

If a mechanism gives its own reverse rates (`REV`), its kf/kr need not agree with any equilibrium constant.
`chemcert.balance` bounds how far they are from the nearest set that some thermodynamic data could give, and from the
mechanism's own thermo file. You give the temperature range and the factor F that matters to you; neither has a default.

| Claim | Question |
|---|---|
| `kf/kr within F of some thermodynamic data at T` | Is there any thermo data for which every tested kf/kr is within a factor F of Kc? |
| `... at every T in the range`, `... at some T in the range` | The same for the whole range, proved between the listed temperatures too. |
| `kf/kr within F of the file's thermo data at T` | The same for the thermo file that comes with the mechanism. |

Each claim is decided twice: `as printed`, and as `compatible with ...`, where rate parameters may be any values that
round to the printed digits.

- `REFUTED` for "some thermodynamic data" comes with a cycle of reactions whose net reaction is empty. No thermo data
  can reproduce these kf/kr within F. It does not mean that the mechanism is wrong: some authors choose measured rates
  for both directions on purpose.
- `VERIFIED` comes with one free energy per species. These are free numbers, not a fit that you could use as thermo data.
- Assumptions: ideal gas, mass action, and every tested line an elementary step. Lines with non-integer coefficients
  are marked as lumped; other lumped steps cannot be recognised from the file.
- Pressure-dependent reactions and those without two explicit rates are not tested. The report counts every excluded
  line by reason. Duplicate lines are tested as a sum.
- You have to trust `balance_check.py`, `mechanism.py` and `reader.py`, and the helpers they use from `check.py`. You do
  not have to trust `balance_search.py`.

```sh
uv run python -m chemcert.balance cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt \
    --range 300 3500 --factor 2 --out out/h2-balance.json
uv run python -m chemcert.balance_check out/h2-balance.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt
```

Two options accept defective thermo files, which are errors otherwise: `--duplicates first` (or `last`) says which entry
counts for a species that has several, and `--repair-columns` accepts a missing or shifted card number or phase letter.
`--leave-out LINE...` leaves out reactions by line number, and `--leave-out-placeholders` those with a placeholder rate: one
direction has n = 0, E = 0 and A an exact power of ten with 0 < A <= 1. The certificates record these choices. The report and the
checker print them, with every card that was repaired and every line that was left out.

Beside each as-printed size the report gives a *resolution*: how much of the size rounding of the rate parameters can
explain along the worst cycle found. A smaller as-printed size can be explained by rounding along that cycle. The
resolution belongs to that cycle and is not a bound over all cycles. It is informational and changes no verdict.

**How many entries are off.** The size is a maximum, so one bad line sets it. `chemcert.balance_count` bounds
N(T, F), the smallest number of entries to leave out so that some thermo data bring every other tested entry within F at
T. An entry is what the checker tests: a line, or a sum of duplicate lines. The lower bound comes from cycles that cannot
have all their entries within F, with weights. The upper bound is a list of entries that is enough to leave out, with
the free energies for the rest: one sufficient set, not "the wrong reactions". The output is an interval at each T,
without a verdict. You do not have to trust `balance_count_search.py`; `balance_count_check.py` is a separate checker.

```sh
uv run python -m chemcert.balance_count cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt \
    --temperatures 500 1000 1500 2000 --factors 2 10 1000 --out out/h2-count.json
uv run python -m chemcert.balance_count_check out/h2-count.json cache/h2_v1b_mech.txt cache/h2_v1a_therm.txt
```

`chemcert.balance_residuals` prints how far each entry is from the mechanism's own thermo file: a histogram with signs, the
number within a factor 1.1, 2, 10 and 1000, and what the large ones have in common. It uses floats and proves nothing.

Results for LLNL hydrogen and n-heptane, with the commands: [notes/detailed-balance.md](notes/detailed-balance.md).
Effect of replacing the n-heptane reverse rates, or the forward rates, on a simulated ignition delay:
[notes/ignition-delay.md](notes/ignition-delay.md).

`python -m chemcert collision` decides, for each reaction direction with two reactant molecules, whether k(T) <= F k_lim(T)
at every T of a range you give, with k_lim the Lennard-Jones collision rate, and writes a certificate that
`chemcert.collision_check` re-checks. For a falloff line k is the printed high-pressure rate constant kinf(T) (in reverse the printed REV rate if there is one, otherwise kinf/Kc), not the rate at any
pressure (a [correction](notes/survey.md#correction-29-december-2026-falloff-lines) of 29 December 2026). For PLOG rates the answer holds at every pressure, given the usual interpolation in
ln P. With `--total` it does the same for the sum of all reactions of the same two
reactants, re-checked by `chemcert.collision_total_check`. See [notes/collision-limit.md](notes/collision-limit.md).

What all these checks find in 13 public mechanisms, and what they do not cover: [notes/survey.md](notes/survey.md).
Our reader had a hole (see "A certified ignition delay" below). It was repaired on 29 December 2026, and the survey of all 13 mechanisms was checked again with the repaired reader: no verdict changed.
Four of the findings compared with their sources, and a search for the fitted ranges of four PLOG lines:
[notes/survey-sources.md](notes/survey-sources.md).

## Certified energies of model solids

Nine experiments prove bounds on energies of periodic model systems. A small checker verifies each certificate with
exact and ball arithmetic, so basis truncation, unconverged iterations and rounding are all covered.

| Experiment | What is proved | Note |
|---|---|---|
| [`experiments/band1`](experiments/band1/) | Bounds on band energies and gaps of a fixed potential at given k-points: the Mathieu operator, and a model with published form factors for silicon | [notes/dft-scoping.md](notes/dft-scoping.md) |
| [`experiments/rhf1`](experiments/rhf1/) | Lower and upper bound on the total energy of a self-consistent model (reduced Hartree–Fock) in 1D | [notes/rhf-1d.md](notes/rhf-1d.md) |
| [`experiments/rhf3`](experiments/rhf3/) | The same in 3D, for a model crystal with a gap: width 1.3e-8 Ry per cell on a 2×2×2 k-grid | [notes/rhf-3d.md](notes/rhf-3d.md) |
| [`experiments/rhf1k`](experiments/rhf1k/) | The 1D energy per cell of the infinite crystal, integrated over the full Brillouin zone, for models with a gap | [notes/rhf-kgrid-1d.md](notes/rhf-kgrid-1d.md) |
| [`experiments/rhf3k`](experiments/rhf3k/) | The same in 3D for one model crystal, chosen because it is easy (gap about 19 times the band width): width 5.1e-4 Ry per cell | [notes/rhf-kgrid-3d.md](notes/rhf-kgrid-3d.md) |
| [`experiments/rhfpsp`](experiments/rhfpsp/) | The same with a published local pseudopotential (fcc helium), k-grid error and the endless tail of the potential included: −1.40586310 ≤ E ≤ −1.40535577 Ry per cell, width 5.1e-4, in 3.1 CPU-hours. This is about a model: no exchange or correlation, a pseudopotential fitted for LDA, one atom per fixed fcc cell at a = 7.4 bohr, states with the period of the lattice. It is not the energy of solid helium and is not to be compared with experiment. It rests on proofs that are not formally verified, on the checker and FLINT, and on a log of the run that is not in the repository. The plane-wave code DFTK, run on the same model in floats, gives −1.4058218 Ry, inside the interval (a test, not a proof) | [notes/rhf-local-psp.md](notes/rhf-local-psp.md) |
| [`experiments/rhfblock`](experiments/rhfblock/) | Several occupied bands at one k-point: the number of levels below a gap, and their sum to 2.7e-6 Ry or better at three k-points, for the same helium model in a cell with four atoms. A prototype: no Brillouin-zone integral and no energy | [notes/rhf-block-kpoint.md](notes/rhf-block-kpoint.md) |
| [`experiments/rhfhcp`](experiments/rhfhcp/) | The same count and sum for hcp helium, two coupled bands, at three k-points to 2.1e-7 Ry, with the kinetic-energy bound (3)' that a full run needs. No Brillouin-zone integral and no energy here: with this method the full run was estimated at 22 CPU-hours, just above our limit of 20. The next row does it with a cheaper bound | [notes/hcp-helium-kpoint.md](notes/hcp-helium-kpoint.md) |
| [`experiments/rhfnband`](experiments/rhfnband/) | The energy per cell over the full Brillouin zone with two coupled bands, for the hcp helium model of the row above: −2.81189987 ≤ E ≤ −2.81131410 Ry per cell of two atoms, width 5.9e-4 (4.0 meV per atom), in 4.4 CPU-hours. This is about a model: no exchange or correlation, a pseudopotential fitted for LDA, fixed atoms at a = 5.23 bohr with the ideal c/a, states with the period of the lattice, and without the ion–ion energy and the constant from the G = 0 terms. It is not a total energy, not the energy of solid helium, and not to be compared with experiment. It rests on proofs that are not formally verified, on the checker, numpy and FLINT, and on a log of the run that is not in the repository. The plane-wave code DFTK, run on the same model in floats, gives −2.8118584 Ry (estimated error 4e-7), inside the interval (a test, not a proof). An attack on the result found no false bound, but it recomputed only 4 of the 338 rows of the log | [notes/nband-zone.md](notes/nband-zone.md), section 11 |

Limits: except in `rhf1k`, `rhf3k`, `rhfpsp` and `rhfnband`, the k-points are fixed and nothing is said about the error of the grid itself. There is no exchange or correlation.
Except in `rhfpsp`, `rhfblock`, `rhfhcp` and `rhfnband`, the potentials are models with few Fourier coefficients. None of these numbers is the energy of a real material.
For LiH, with two occupied bands, float estimates say that the method of `rhfpsp` is far too expensive, because the gap is small: [notes/lih-scoping.md](notes/lih-scoping.md).
Of five other crystals, float estimates left only hcp helium affordable. Measured times then put it at the limit, a cheaper bound on the k-grid error brought it well below, and it has now been run (`rhfnband`); molecular hydrogen is not: [notes/crystal-screening.md](notes/crystal-screening.md).
The inequalities for a full run with several bands on such a lattice are proven on paper, under conditions that a program can test. A language model of another family has read the newest part, the strip, and the list of tests for a checker, only partly blind: it found no wrong factor or inequality in the strip, but tests missing from the list, which we have added. Nobody else has read these corrections. The program now exists, for local potentials and with hcp helium as its only crystal: [`experiments/rhfnband`](experiments/rhfnband/). A language model of another family has read it too; it found no false bound, but it did not run a full certificate. The full run on hcp helium has since been done, and a language model of that family tried to refute its result. It recomputed the sum from the logged rows and 4 of the 338 rows, and found no false bound. It did find that the program can be misled by an altered log. Our log has one row per task: [notes/nband-zone.md](notes/nband-zone.md), section 11.
The bounds carry over to nonlocal pseudopotentials, up to one norm not yet proven, but the first such crystal, fcc argon, would need about 156 CPU-hours, mostly because its gap is small: [notes/nonlocal-scoping.md](notes/nonlocal-scoping.md).
A more direct bound on the k-grid error, proven on paper, brought the estimate for hcp helium from 22 to about 4 CPU-hours (the run took 4.4) and that for argon from 156 to about 40, still too many: [notes/direct-strip.md](notes/direct-strip.md).
For the two-electron Schrödinger equation itself (He, and H2 at 1.4 bohr), without functional or pseudopotential, float estimates say that proven energy intervals below 1 kcal/mol are affordable: [notes/two-electron-scoping.md](notes/two-electron-scoping.md).
For He this is done: −2.903759580 ≤ E ≤ −2.903724105 Ha, so an ionisation energy between 0.903724105 and 0.903759580 Ha, for a fixed point nucleus and without relativity (together they shift the measured value by about 0.15 mHa, more than this width, so the interval does not contain it); a 249-line checker verifies it in about 1.5 s: [notes/two-electron-helium.md](notes/two-electron-helium.md).

### Checking a claimed total energy

For the two helium models of `rhfpsp` (fcc) and `rhfnband` (hcp), `src/chemcert/energy_claim.py` checks a total energy that someone states with a
tolerance. It adds the two constants that the intervals above leave out, the ion–ion (Ewald) energy and the G → 0 rest of the potential, as balls,
and answers VERIFIED (our interval lies inside the claimed range), REFUTED (the two are disjoint) or UNKNOWN. A claim, `claim.json`:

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

This one is VERIFIED. The stored interval is not recomputed; the answer prints its assumptions and the command that recomputes it. A claim about any other
model gets no verdict. The intervals are 0.51 (fcc) and 0.59 mRy (hcp) per cell wide, so a mistake smaller than that can pass: [notes/energy-claims.md](notes/energy-claims.md).

## A certified ignition delay

[`experiments/vign1`](experiments/vign1/) proves an interval for the ignition delay of a hydrogen mechanism as printed, in an ideal
constant-volume reactor. The relative width is 5.3e-15 at 1100 K and 1 atm. It is a statement about the model, not about real
hydrogen. For one methane/air mixture (stoichiometric, 1500 K) with GRI-Mech 3.0 as printed, a second checker accepts an interval at 1 atm
(1.1002e-3 s, relative width 2.8e-22) and one at 10 atm (1.7216e-4 s, 3.0e-22). The case at 10 atm was fixed in advance and passed on its first run with the same settings. A second engine attacked that checker. The mathematics held; one hole, a file that changes between two readings, was found and is repaired
([notes/attack-moving-frame.md](notes/attack-moving-frame.md)). **A second hole was in our reader:** it dropped, without a remark, a reaction that starts with a species named SPEC or SPECIES. Found and repaired on 29 December 2026: the reader now refuses what it does not understand exactly and accounts for every line.
All these certificates, hydrogen included, were checked again with the repaired reader and accepted. Forged versions of the methane certificate at 1 atm were tried: only the one that uses this hole passed, and many got no verdict; of the one at 10 atm none was tried. The argument and the numbers: [notes/validated-ignition.md](notes/validated-ignition.md).
Against one measured methane delay (1770 K, 0.737 atm) such a certificate is not worth building: in floats the model sits 1.35 % outside the edge of the stated uncertainty, less than the effects it leaves out: [notes/measured-delay-scoping.md](notes/measured-delay-scoping.md).
Nor against the mole fractions of one methane jet-stirred reactor experiment (1175 K, 107 kPa): in floats the model ignites 4 K below that point, inside the stated ±5 K: [notes/jsr-scoping.md](notes/jsr-scoping.md).

## Merge check

`python3 -I tools/check.py` is the merge check, run locally and on CI. It runs the tests with the locked dependencies.
CI runs `tools/fetch.py` first. Tests whose downloaded file is missing are skipped and listed with the reason, so a
download failure does not fail the build. A file with the wrong sha256 is never used: it is set aside as
`NAME.unverified`.

After any change to a checker or reader in `src/chemcert`, before the merge, also run `uv run python tools/recheck.py --all`
(`--quick` while working). It repeats the published runs and compares them with the numbers in the notes. CI does not run it,
because it is too slow.
