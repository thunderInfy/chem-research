# The gap route with n bands and projectors: the energy checker

`energy.py` takes trial data and prints an interval for the energy per primitive cell of a crystal in one stated model: **the restricted
Hartree-Fock energy functional without exchange and without correlation, GTH pseudopotential, one volume, all k of the zone.** Every
interval below is for this model and no other, and says nothing about real argon or helium.

**What E is.** The electronic energy per primitive cell with the G = 0 coefficients of the Hartree potential and of the local ionic potential set to zero
([formula](PROOFS.md#1-the-energy)). It leaves out the ion-ion (Ewald) energy and the finite G = 0 constant of the local pseudopotential. For our argon lattice these are
−29.2262124246 and +0.0560197542 Ry per cell, together −29.1701926704 Ry. The three numbers are floats, not enclosures, and are not in the intervals.

For fcc argon (a = 10.04 bohr, one atom, 8 electrons, 4 bands, two radial s projectors and one radial p projector, which is three columns) the interval rests on a hypothesis about the spectrum that
`energy.py` alone **ASSUMES and does not prove: λ₅(H(k)) ≥ β' for all k**. `join.py` proves it in the same run. Here H(k) = |k+G|² + v + V_nl(k) with the *exact* projectors, not their Taylor polynomial, and v is the potential of
the trial density of the file, cut and rounded: zero beyond the last shell of the density, and multiples of 2⁻⁵⁶ inside. We write w⁰ for the same potential neither cut nor rounded. On the modes that are kept, 0 < |G|² ≤ nq u²
(nq = 1126 for our argon files), the program tests that no coefficient of v is more than one such unit from that of w⁰, which is what the [gap check](GAP.md) allows. Beyond them v is zero, and
w⁰ may be farther away than one unit; the sum of |w⁰_G| over that tail is bounded and charged in τ. The gap check is a separate program (`gap.py`, Lemma 7). **`join.py` runs both on one file**, compares the objects that the two really used and prints an
interval only if every cell of the gap check passed in that run ([the argument](PROOFS.md#8-the-join), [the result](#coarse-argon-β-proved-in-the-same-run)). For helium the gap is proved by `../gaproute/check.py`,
which is called. The proofs and the arithmetic that all intervals need are listed [below](#what-an-interval-rests-on).

The mathematics is Propositions 1 and 3 of [`notes/gap-route-general.md`](../../notes/gap-route-general.md) and Theorem 2 of
[`notes/gap-route-projectors.md`](../../notes/gap-route-projectors.md); what stands in neither is in [PROOFS.md](PROOFS.md). Models of another family have read this in clean rooms: `energy.py`
[once](reading-energy.md), before its last repairs, and the join with its argument twice ([first](reading-join.md), [second](reading-join-2.md)). [Below](#who-has-read-the-join) is what the second reading covered. No person outside
the team has read any of it. Energies in Ry per cell. "Proved" means proved by the program under the
[assumptions](#what-an-interval-rests-on). The other numbers are of three kinds: exact parameters that we chose (ν, d, K_p, β'), bounds rounded outwards, which are written with ≤, ≥, "at least" or "at most", and floats or values
rounded for display, which bound nothing.

## Results

### Coarse argon, β' assumed

    -6.14660647043455 <= E(ar) <= -6.14660505768312 Ry per primitive cell (one atom); width 1.413e-6 Ry
    ASSUMED, not proved here: lambda_5(H(k)) >= beta' = 0.642345

in the model stated above and in no other. Record: `results/ar-coarse.json`. Trial data: 80 columns on the 29 363 waves |G| ≤ 19, frames of degrees 8-6-4
on the three wedges, density on |G| ≤ 21, ν = 0.576, d = 9, K_p = 28.

| term | Ry | charged |
|---|---|---|
| residual, 2R/(δ(1−ε)) | 1.0222e-6 | below |
| frame, 2m̄q/(1−ε) | 1.9504e-7 | each end |
| projectors, 2ne | 2.0479e-10 | each end |
| density, ½(a + 2c_K q)² | 1.7025e-11 | above |
| potential, 2nτ | 1.4757e-12 | each end |
| rounding | in the other rows | no row of its own: the ends are the ends of the balls in which everything is computed |

B₀ = −6.1466052529438, R = 6.6486e-8 Ry², q = 4.94037527e-8, ε = 0.001804, μ = 0.06408, m̄ = 1.9704, δ = 0.13031. 2525 s of CPU on a machine shared with other
jobs, 2.64 GiB, one thread. The largest rounding error of a coefficient of v is 0.49943 units of 2⁻⁵⁶.

The values in this section are midpoints rounded for display, and none of them is a safe bound. The fraction `lower` of the record is a proved lower bound of E and `upper` a proved upper bound; they say nothing about a single term.
Safe bounds of B₀, R, q, ε, μ, δ, e and of each charge are the pairs of fractions in the field `exact` of the record. The radius that the program prints beside B₀ (2.8e-14) includes what printing in decimals adds, so it is larger than the rounding in the computation.

**The records were made again** after the repairs, without interruption and from empty state directories; no part was read back. The printed intervals did not change. The
exact ends moved outwards, by at most 2.6e-20 Ry below and 1.6e-22 Ry above. The cause is that each part now goes through its stored form, which is a little wider, also in a run in one
piece. With this step left out, the repaired program gives the old ends of hcp at ν = 0 and of the small case with projectors bit for bit. We did not repeat this
for the large argon run, whose ends moved by 1.3e-20 and 1.1e-22.

They were made once more after the reading of the join, because the programs had changed: again from empty state directories, with no part read back. All four records (coarse argon, the join, hcp at ν = 0 and at
ν = 1/40) have the same fractions for both ends as before. New are the field `exact` and, in the join, the bound of the fourth level. The memory is now labelled GiB, the unit it was always measured in.

**q.** An independent program in floats gave q = 4.94019e-8. The difference from 4.94037527e-8 is real and not a matter of display. That program integrated with 13 × 10 × 8 Gauss points on a wedge,
and 18 × 13 × 9 are enough by the degrees to integrate this polynomial exactly, in exact arithmetic (that fewer are not enough is not shown). With those points the floats give 4.94037527232e-8 as well. This
is a float evaluation with rounding errors that nobody has bounded, so it supports the value and proves nothing.

The float study expected R = 6.9e-8, q = 5.2e-8 and a width of 1.31e-6. The width is larger mainly because that estimate took 1.3 for m̄ and the program has a bound of
about 1.97; this makes the frame term 1.3e-7 larger.

**The float energies.** The 8³ mesh of the float study gives −6.146604890 as displayed here, and −6.146604890223843 in `../argon_float/results.json`. The displayed number is 1.677e-7 *above* the interval, the other 1.675e-7. If the
interval holds, the displayed number differs from E by at least 1.676e-7 and the float of the file by at least 1.674e-7. The comparison does not say why: the mesh, the finite basis, the self-consistency and the rounding of the float runs are not
bounded. The next table suggests that most of it is the mesh. With the same waves (floats, sphere 21):

| mesh | 6³ | 8³ | 10³ | 12³ |
|---|---|---|---|---|
| energy | −6.146595285 | −6.146604890 | −6.146605272 | −6.146605293 |

The steps are 9.6e-6, 3.8e-7 and 2.1e-8. The values at 10³ and 12³ are inside the interval, 2.1e-7 and 2.4e-7 below its upper end. The 12³ run started from the 8³
density and was read after two steps, with a density term of 1.5e-11; it is not in `../argon_float/results.json`. No setting was changed after the interval was seen.

### Coarse argon, β' proved in the same run

    PROVED: -6.14660647043455 <= E <= -6.14660505768312 Ry per primitive cell; width at most 1.413e-6 Ry, rounding included

The printed width is that of the exact ends in the record, 1.41275141579…e-6 Ry, rounded up. The two printed decimals are rounded outwards and are 1.41275143e-6 Ry apart (exactly); this is below the printed width too.

This is the result of `join.py` on the same trial file, for the same E in the same model: fcc argon, a = 10.04 bohr, reduced Hartree-Fock **without exchange and without
correlation**, GTH-PADE-q8, the Ewald energy and the G = 0 constant left out. It says nothing about real argon. λ₅(H(k)) ≥ β' = 0.642345 Ry for all k is not assumed
here. Record: `results/ar-coarse-join.json`. The [argument](PROOFS.md#8-the-join) and this record were in the second outside reading ([below](#who-has-read-the-join)).

**The gap of the trial operator.** H(k) = |G+k|² + v + PhP† has the cut and rounded trial potential v, and H⁰(k) = |G+k|² + w⁰ + PhP† the trial potential w⁰ itself. The same run proves for all k and k'

    λ₄(H(k))  ≤ 0.5120312 Ry   and   λ₅(H(k))  − λ₄(H(k'))  ≥ 0.1303138 Ry,
    λ₄(H⁰(k)) ≤ 0.5120312 Ry   and   λ₅(H⁰(k)) − λ₄(H⁰(k')) ≥ 0.1303138 Ry,

from λ₄(H(k)) ≤ ν − μ/(1+ε) + e, with τ added for H⁰, and λ₅ ≥ β' for both. The two pairs differ only beyond the digits shown. This is a statement about the operator of the trial density.
This does not establish the gap at a self-consistent minimizer, and it says nothing about the gap of real argon. The energy interval does not use this statement. The proof is in [PROOFS.md](PROOFS.md#8-the-join).

- **Gap half:** m = 2, 24 cells, all computed in this run, about 2 minutes. The smallest margin is at least 0.02004 Ry.
- **Energy half:** from an empty state directory; no part was read back.
- **What the two halves used**, compared: nq = 1126, the 1052 integers of the density, also at each of the 39 596 vectors; the constants, h and the radii; the projectors at k = W/2, which
  differ by at most 2.83e-17 (a bound, on the 93 729 rows that are kept). v is in the class of potentials of the gap check: on the modes that are kept its largest distance from the coefficient of w⁰ is about 0.49943 units of
  2⁻⁵⁶, and at most 1 is allowed.
- **Account:** β = β' − e − ν with e ≤ 2.56e-11, so about 0.06634499997. The account is checked in exact fractions: leaving e out of β, or 8e or 8τ out of an end, is refused on the numbers of this run.
  [PROOFS.md](PROOFS.md#8-the-join) says what the account cannot find.

The exact ends are, as fractions, those of `results/ar-coarse.json`, and so are R, q and all terms. This is what should happen: the energy half is the same code, by the hashes, on the same file and machine, and its
only random numbers are the vector of a check that can refuse a run and never chooses a value. Nothing proves that two runs agree bit for bit; these did. So the agreement is a test of the join and no second computation of E. The table and the remarks above hold here as well. 2669 s of CPU and 2.89 GiB, one thread, on a machine shared with
other jobs (2525 s and 2.64 GiB for `energy.py` alone).

### Fine argon, β' proved in the same run

    PROVED: -6.14660530423489 <= E <= -6.14660529430144 Ry per primitive cell; width at most 9.934e-9 Ry, rounding included

The printed width is that of the exact ends in the record, 9.9334363264…e-9 Ry, rounded up. The two printed decimals are 9.93345e-9 Ry apart (exactly), also below the printed width.

This is the result of `join.py` on the fine trial file, for the same E in the same model: fcc argon, a = 10.04 bohr, reduced Hartree-Fock **without exchange and without correlation**, GTH-PADE-q8, 4 bands. E is the electronic energy
without the Ewald energy and the G = 0 constant. It says nothing about real argon. Record: `results/ar-fine-join.json`. Trial data: 130 columns on the 39 597 waves |G| ≤ 21, frames of degrees 12-8-6 on the
three wedges, the same density as the coarse run, ν = 0.576, d = 9, K_p = 28. sha256 of the trial file c74d8c36…, of its density 6255718a… ([in full](#trial-files)).

| term | Ry | charged | part of the width |
|---|---|---|---|
| residual, 2R/(δ(1−ε)) | 8.898e-9 | below | 89.57 % |
| frame, 2m̄q/(1−ε) | 3.0455e-10 | each end | 6.13 % |
| projectors, 2ne | 2.0479e-10 | each end | 4.12 % |
| density, ½(a + 2c_K q)² | 1.3957e-11 | above | 0.14 % |
| potential, 2nτ | 1.4757e-12 | each end | 0.03 % |

R = 5.80e-10 Ry², q = 7.7281e-11, ε = 8.601e-5, μ = 0.06409, m̄ = 1.9702, δ = 0.13043. These are midpoints rounded for display and no safe bounds, as in the table above; the safe ones are in the field `exact` of the record.

**What dominates the width:** the residual. The interval is 142 times narrower than the coarse one and lies inside it. The interval of the coarse run was not used for this one; both runs share the programs, the density and the gap check, so the
agreement is no independent check of these. The float energy of the 8³ mesh is 4.043e-7 Ry above the upper end as displayed above, −6.146604890, and 4.041e-7 with the digits of the file. The 10³ and
12³ values in the table above, −6.146605272 and −6.146605293, were inside the coarse interval and are now above the fine one, by about 2.2e-8 and 1e-9. They are floats of finite meshes without error bounds, so this is no contradiction.

- **Gap half:** β' = 0.642345, m = 2, all 24 cells computed in this run, the smallest margin at least 0.02004 Ry. The density is that of the coarse run, and so are the margins.
- **Gap of the trial operator:** at least 0.1304288 Ry between the fourth and the fifth level, for all k and k', with λ₄ ≤ 0.5119162 Ry. Both bounds hold for H(k) with v and for H⁰(k)
  with w⁰, as in the coarse run. This does not establish the gap at a self-consistent minimizer, and it says nothing about the gap of real argon.
- **Energy half:** from an empty state directory, in one piece; no part was read back. 6420 s of CPU, 3.46 GiB, one thread.

The estimates of R and q and of the width [below](#what-the-fine-run-will-cost) were made before the run, and no setting was changed after the interval was seen. Nobody outside the team has read the record of this run or this section.

### Who has read the join

Two clean-room readings by a model of another family; no person outside the team. Neither reader had a trial file or made a run of ours.

- The [first](reading-join.md) was of an earlier version, before the bound of the fourth level. [What was done](answer-join.md).
- The [second](reading-join-2.md) was of the repaired version: PROOFS.md, this file, GAP.md, the programs, the tests and the record of the coarse join as they were then. It did not run the tests and made checks of its own with the
  standard library. It accepted the coarse interval, the bound of the fourth level and the gap of the trial operator, under the assumptions and for a run without interruption. It found sentences that say too much, missing premises in
  the text of section 8, a wrong label of the printed width and gaps in the tests. [What was done](answer-join-2.md).
- Not read by anybody outside the team: the fine run with its record and texts, and everything that was changed after the second reading.

Not a reading, but a check of the value: a model of another family computed the energy of the argon model from its definition alone, without our programs or numbers, and got −6.146605295 ± 2e-9 Ry. The ± is an
empirical allowance in floats. It overlaps the interval of the fine run, and proves and narrows nothing ([`argon_blind`](../argon_blind/README.md)).

### hcp helium

The trial data of `../gaproute/certificates/hcp.xz`, n = 2, no projectors, the gap proved by `../gaproute/check.py`. Records: `results/hcp.json`, `results/hcp-nu.json`.

| | lower | upper | width |
|---|---|---|---|
| main (`../gaproute/results/hcp.json`) | −2.81185848654409 | −2.81185843609208 | 5.0452e-8 |
| this program, ν = 0 | main − 2.8e-16 | main − 4e-19 | 5.0452e-8 |
| this program, ν = 1/40 | −2.81185848663319 | −2.81185843602331 | 5.0610e-8 |

The differences at ν = 0 come from rounding: other Gauss points and another bound of the top eigenvalue. At ν = 1/40 the interval overlaps main's and
contains it. It is 1.6e-10 wider, since m̄ is 0.590 and not 0.556, and R is 3.260e-9 and not 3.255e-9. 589 s of CPU and 2.56 GiB, and 596 s and 2.44 GiB.

### A small case with projectors

`direct.CASE`: few waves, Taylor degree 2, K_p = 9. `direct.py` builds H(k) as a dense matrix in floats, takes the projectors from `../rhfnonlocal/estimate.py`,
gets their Taylor polynomial from values on a circle, and integrates with two more Gauss points on each axis. It shares with the checker the reader of the trial data, the
integers v and the matrix h, so an error in those would not be seen here.

| | checker | direct (float) |
|---|---|---|
| B₀ | −8.47324518312021 ± 5.7e-15 | −8.473245183120191 |
| R | 14.185673 ± 2.7e-8 | 14.18567297301464 |
| q | 0.040698 ± 3e-7 | 0.04069829792367 |
| \|σ − s\|² | 11.0611 ± 2.4e-5 | 11.0610759446 |

The direct \|σ − s\|² is 2.4055e-5 from the middle of the ball as displayed, so just outside the displayed radius. The direct B₀ is 1.9e-14 from the middle of the ball and so outside the radius shown; it is a float without an error bound, and the test allows for that.
At this degree e is 31 Ry, and the case is run with β' = 63 Ry only to get through the formulas. No level is proved to lie there, and the interval says nothing.

### What the fine run will cost

Measured in CPU seconds on this machine under load, one thread, d = 9. The last column is the trial file of the fine run itself (K = 21, see "Trial files"); the
column before it has the same shape on the waves of K = 19.

| part | r = 80, 8-6-4, K = 19 | r = 130, 12-8-6, K = 19 | r = 130, 12-8-6, K = 21 | times in a run |
|---|---|---|---|---|
| Taylor table | 10 | 18 | 12 | 1 |
| inner products with the Taylor coefficients | 150 | 202 | 207 | 1 |
| the other inner products | 44 | 70 | 81 | 1 |
| one slice of the Chebyshev grid | 7.9 | 17.6 | 17.0 | 3 × 35, fine 3 × 43 |
| one slice of the Gauss grid | 14.6 | 29.0 | 30.1 | 3 × 28, fine 3 × 40 |
| sum | 2260 | 6040 | 6110 | |

One slice of each kind was timed, in the first wedge. The sum for the coarse shape is 2260 s and the whole coarse run took 2357 s when this was measured (2525 s for the record of now);
the rest is the search for the top eigenvalue and the density. So the estimate for the fine run is about 6200 s, **1.7 CPU hours (say 1.7 to 2.3, since the machine is shared)**. Running the gap
check in the same process adds 2 to 3 minutes. Peak memory over these parts was **3.4 GB** at K = 21, and 3.4 GiB at K = 19; the search and the final density were not measured at this size, so allow
4 GiB. The float study had 2.9 h and 1.0 GB; the memory is larger because of the Taylor coefficients.

The slices are independent of each other, but the Gauss slices of a wedge need all its Chebyshev slices. So the run can be split by wedge, at a cost of about 6
minutes of inner products and 4 GiB for each process, or 35 to 40 minutes for each wedge. The program has no option for one wedge yet. Without one, a run that
is cut off continues from `--state`. It repeats the slice it was in, the inner products, the search over the angles and the transforms of every wedge, and the final density.

**The width to be expected is 9.9e-9 Ry**, an estimate from floats. R and q below come from `frame.py R` on the density and columns of the fine file; δ comes from
its top eigenvalue, with m̄ and e of the coarse run. The terms are 2R/(δ(1−ε)), 4m̄q/(1−ε), the density term 1.4e-11 and 4ne = 4.1e-10.

| Gauss points per axis | R | q | width |
|---|---|---|---|
| 10 | 5.95e-10 | 1.07e-10 | 1.03e-8 |
| 12 | 6.31e-10 | 1.41e-10 | 1.11e-8 |
| 16 | 5.843e-10 | 0.771e-10 | 0.99e-8 |
| 20 | 5.843e-10 | 0.773e-10 | 0.99e-8 |

With 10 and 12 points the integrals are not converged; 16 and 20 agree to 0.01 % in R and 0.2 % in q. So the 6.0e-10 and 1e-10 of the float study (10 points) were 2 %
and 38 % too high. The checker uses 40, 27 and 25 points, enough to be exact for these polynomials. What it may add is its bounds of μ, m̄ and ε, which it
proves and which are a little worse than the floats: in the coarse run 1/δ and m̄ are both bounds of this kind. This text and the table were written before the run.

**What it did cost:** 6420 s of CPU (1.78 h) and 3.46 GiB with the gap check in the same process, on a machine with 4 cores and a load between 3 and 13 from other jobs; 2.6 h on the clock. The estimate was 1.7 to 2.3 h and 4 GiB. Just before the
run one slice of each kind took 15.7 and 38.5 s, which gives 2.0 h. The expected width was 9.9e-9 Ry, and the run has 9.934e-9. R came out at 5.80e-10,
0.7 % below the 5.843e-10 of the table above, and q as expected; we did not look for the cause of the difference in R.

### Trial files

They are not in git; `scratch-argon/` is ignored. The density and the columns were computed again with the committed programs of `../argon_float/`, and are not copies
of the files of the float study, whose sha256 are 640ed37b… and fdf51706….

**With one thread and an empty `scratch-argon/` the commands below gave both trial files again byte for byte, on the machine we used.** With two threads, the default of `scf.py`, they did not. This is what we saw in these runs;
nothing proves that another run gives the same bytes. What was run:

| run of `scf.py run ar 21 21 8` | steps | largest difference of ρ from the one-thread run | what follows from it |
|---|---|---|---|
| one thread, nothing in `scratch-argon/` | 10 | | `ar-19-80-864.xz` with the sha256 below, so the same density digest |
| two threads, nothing in `scratch-argon/` | 10 | 1.3e-15 | another density digest, 355a1979…, and another trial file (fine: 6bf3555a…) |
| two threads, started from the finished density with K = 11 (`ar-11-21-8` as last argument) | 5 | 3.5e-7 | another density; no trial file was made from it |

So the number of threads changes the last digits and not the number of steps. An earlier text here said that a rerun differs by 3.5e-7 and takes another number of steps. It compared a run from nothing with an older density
(sha256 3fb728e1…), and the two had different starts: the log that we take to be that of the older density begins at a density term of 2.8e-8 and has 5 steps, and our run from the K = 11 density repeats it, step by step, to the digits
printed. (That this log belongs to 3fb728e1… we infer from its time and directory.) Both runs are converged: the loop stops when the density term is below 1e-13 Ry, and that leaves a freedom of about this size in ρ. The energies agree to 3e-14 Ry.

The run time is stored in the `.npz` of the density, so its sha256 usually changes from run to run, also when the density is the same. We tested no other machine, BLAS or version of the libraries; there the bytes may differ. None of
this touches the proof: an interval is proved for the file used, whatever its origin. Another trial file may give another interval for the same E, narrower or wider, or none if a test fails.

For the coarse file, with an empty `scratch-argon/` and both variables set to 1 as below, the commands are those under [Commands](#commands).

| file | sha256 |
|---|---|
| `ar-21-21-8.npz` | ac01c3a18821827c26448975dc16ebf564637f56f165d8a57733c40bcf7276c8 |
| `columns-ar-21-21-8-19-160-4.npz` | 9b1cbab5efc9759502f3a6bc7fb3a358d6c846d79e4b26b3cce40e446d848093 |
| `ar-19-80-864.xz`, the file the interval is computed from | f940627a57450dce0c7d0d65557b9acdc06c03194c64c19e1b95d8a421940c3d |
| the trial density in it, as printed by the checker: **the gap check must use this one** | 6255718a8672dd1b47197923a1e8a1f4972de3efdd4f37db66fbfbb1841542f8 |

**The file of the fine run.** K = 21, 130 columns, degrees 12-8-6, computed with the committed programs (the trial data themselves are floats; the checker does not
trust them). With an empty `scratch-argon/`:

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    uv run python -u experiments/argon_float/scf.py run ar 21 21 8
    uv run python -u experiments/argon_float/frame.py columns ar-21-21-8 21 300 4
    uv run python -u experiments/gaproute_bands/make_argon.py scratch-argon/ar-21-21-8.npz \
        scratch-argon/columns-ar-21-21-8-21-300-4.npz scratch-argon/ar-21-130-1286.xz --columns 130 --degrees 12-8-6

The first two also write to `../argon_float/results.json`; put that file back afterwards.

| file | bytes | CPU s | sha256 |
|---|---|---|---|
| `ar-21-21-8.npz` | 1 264 763 | 236 | usually changes from run to run, because the run time is stored in it |
| `columns-ar-21-21-8-21-300-4.npz` | 95 991 184 | 285 | 32e345b07472e84b42f04b73f5fc85ef998b2028bd4bf496adb0d8fd0bf3c9f3 |
| `ar-21-130-1286.xz`, **the trial file** | 14 365 880 | 65 | c74d8c36f756eadfe622d8869307542b61831c9b42035edfbf8e38f5cb3d3d71 |
| the trial density in it | | | 6255718a8672dd1b47197923a1e8a1f4972de3efdd4f37db66fbfbb1841542f8 |

The one-thread recipe was run twice on this machine for the fine file, with the same columns file and the same trial file. (Those two runs called the functions of the first two programs with another scratch directory.)

*Same density?* **Yes, it is exactly the density of the coarse run**: the digest in the last row is the one in the table above. So the gap proved in
`results/gap-m2-0.642345.json` holds for the fine run too. `gap.py --m 2 --beta 0.642345` was run again on the fine file: all 24 cells hold, with the same margins,
the smallest 0.02004 Ry (cell 8).

*Is the 8³ mesh good enough?* Yes. The density enters the width only through (a + 2c_K q)²/2. For the fine frame against this density that term is 1.4e-11 Ry
(float, 8 Gauss points per axis), and 2c_K q is about 1e-9 against a ≈ 5.3e-6. That is 0.14 % of the expected width, and no finer mesh can gain more than that. The float
study has 2.6e-12 Ry for the same term between the 8³ and the 10³ densities, and 7.7e-10 Ry between 6³ and 8³, where it would start to count. That the
*energy* still moves by 3.8e-7 Ry from 8³ to 10³ does not matter here: that is the error of a sum over mesh points, and the checker integrates the trial state over the whole zone.

## What is computed

A(k) = |k+G|² + v + P^hP^\* is the operator that the program integrates, with the polynomial projectors P^; H(k) stands for the one with the exact projectors. For helium they are the same. ν is one level for the whole zone,
U(k) the trial frame (4 columns for argon), S = U\*U, M_ν = U\*(A−ν)U, F = S − 1, and X a matrix polynomial of bounded degree, one for each wedge ([Degrees](#degrees)). β = β' − e − ν > 0 and M_ν ≤ −μ < 0 are tested. ‖·‖_F is the
Frobenius norm, |·| of a matrix the operator norm, ‖f‖²_h = Σ_{G≠0} h_G|f_G|² and |f|_h its root. With δ = β + μ/(1+ε), R = ⟨‖(A−ν)U − UX‖_F²⟩, q = ⟨‖F‖_F²⟩ and

    B₀ = 2νn + 2⟨Tr[(1−F)M_ν]⟩ − ½‖s‖²_h

the energy lies in

    [ B₀ − 2m̄q/(1−ε) − 2R/(δ(1−ε)) − 2nτ − 2ne ,  B₀ + 2m̄q/(1−ε) + ½(a + 2c_K q)² + 2nτ + 2ne ].

[PROOFS.md](PROOFS.md#2-the-residual-term) has a direct proof. |S − 1| ≤ ε, |M_ν| ≤ m̄, τ ≥ Σ|θ_G| (θ = w⁰ − v: the rounding of v and the tail that is cut), a ≥ |σ − s|_h, e as below. Here
σ is the density of U(1−F)U\* = U(2−S)U\*, for two spins, averaged over the zone and the group. e pays for the difference of H and A, in the energy and in β. n is the number of bands. The number of atoms enters in the structure factor and
in the bound of the tail of the potential (`energy.tail`); with projectors only one atom, at the origin, is allowed (`nonlocal_symmetry`, `taylor.table`). The number of electrons is 2n.

**ν.** For fixed U and A, moving ν up by t ≥ 0 lowers β by t and raises the best possible μ by between t(1−ε) and t(1+ε), so the best δ changes by between −2εt/(1+ε)
and 0. The program computes μ, m̄ and X again for each ν, and these may change more. Also β has to stay positive: for the coarse argon run ν + 0.07 Ry is already refused.

### The rule for e

V_nl = P h P\*, and the program uses P^ h P^\*, where P^ is the Taylor polynomial P~ of total degree d about W/2 on the rows |G| ≤ K_p, zero on the
others, with every coefficient rounded to an integer times 2⁻⁵⁶.

**Claim.** If |(P − P~)h^{1/2}| ≤ δ_P and |(P~ − P^)h^{1/2}| ≤ η, then |P h P\* − P^ h P^\*| ≤ e := (δ_P + η)(2|Ph^{1/2}| + δ_P + η).
*Proof.* h ≥ 0 for argon (tested by `bounds.py`), so B = Ph^{1/2} and D = (P − P^)h^{1/2} exist and |D| ≤ δ_P + η. P^h^{1/2} = B − D, and
BB\* − (B−D)(B−D)\* = BD\* + DB\* − DD\*, of norm ≤ |D|(2|B| + |D|). ∎

Then |⟨Tr (V_nl − P^hP^\*)γ⟩| ≤ ne for every γ with 0 ≤ γ ≤ 1 and mean trace n, so with two spins the energies of the two models differ by at most 2ne
(Proposition 3), and this is charged at each end. h^{1/2} is never formed: η uses |Ah^{1/2}| ≤ |A|_F |h|^{1/2}, and h enters the products as an enclosure of
its exact entries. δ_P and |Ph^{1/2}| are computed by calling `../gaproute_projectors/bounds.py`; no number of the note is typed in.

At d = 9, K_p = 28, rounded for display and so not safe upper bounds: δ_P ≈ 2.5517e-12, η ≈ 2.4422e-13, |Ph^{1/2}| ≈ 4.5778, e ≈ 2.5598e-11 Ry, so 4ne ≈ 4.10e-10 Ry for the two ends together. The projector
note has 4ne ≤ 3.8e-10; it does not count η, which is the difference.
e is a crude bound: in the small cases of the tests it is 32 to 75 times the largest sampled |V_nl − P^hP^\*| (a float).

### Degrees

All degrees here are upper bounds: a leading coefficient may be zero. Let U have degree at most m in one of the coordinates u, v, w of the cube (for argon 8, 6, 4).

- The map to a wedge is k = u((1−v)a + v((1−w)b + wc)): degree 1 in each of u, v, w separately. So a polynomial of total degree d in k has degree ≤ d in
  each. The hcp prism map has degree 1 in each too.
- A(k) = |k+G|² + v + P^hP^\* has degree b = max(2, 2d), with d = 0 for helium. S has 2m, **M has 2m + b**, and 2m + b + 1 Chebyshev points determine it.
- X is taken of degree ≤ 2m + 2: the Chebyshev coefficients of M_ν up to there, rounded to floats, which are then exact data. Any X of this degree is allowed,
  but it has to be ONE polynomial for the whole wedge, or the count of Gauss points is wrong. So its floats are stored with the wedge in `--state`, and a run that continues
  uses those. What is read back is tested for its shape, for pairs and for finite numbers. Nothing tests that it was made from the values on the grid, and the proof does not need that: another X of this degree
  gives another R, which is computed with it. Each stored Gauss slice has to carry the digest of the X in use. If X is missing, it is made again when the wedge has no Gauss slice yet, and the run is refused when it has one.
- AU has m + b and UX has 3m + 2, so ‖(A−ν)U − UX‖_F² has degree **max(6m + 4, 2m + 2b)**. The others are lower: Tr(2−S)M_ν has 4m + b, which is at most the
  mean of 6m and 2m + 2b; |S−1|² and the density have 4m.
- The Jacobian adds 2, 1, 0 in u, v, w (6u²v for a tetrahedron) and 1, 0, 0 (2u) for the hcp prism.
- N Gauss points are exact up to degree 2N − 1, so N = ⌊(degree + Jacobian)/2⌋ + 1.

At 8-6-4 and d = 9: 28 × 25 × 23 Gauss points and 35 × 31 × 27 Chebyshev points on each wedge. The rule of the note, 3m + 4 or m + 2d + 2, is the same
with the Jacobian's 2 in every coordinate: 28 × 26 × 24. For helium this program takes 3m + 3 where the note has 3m + 4, in the coordinates without Jacobian or
with one power of it; the interval is the same to 3e-16.
The tests take a random frame, and find that one point more gives overlapping balls, and that one point fewer in any coordinate gives a disjoint ball for at least one of the three
scalars; they do not look at the density matrix. For the degree of M they compare one entry at one point.

### Symmetry

The frame, X and the polynomial projectors on the images of a wedge are *defined* as the rotated ones ([PROOFS.md, section 7](PROOFS.md#7-rotated-pieces)). Nobody needs the rounded Taylor
polynomial to have the symmetry. The integral over the wedges then stands for the whole zone if A(kT) is A(k) up to a permutation of the rows with signs. For hcp the characters χ of s and v
are computed and compared as in `core.py`. For argon `nonlocal_symmetry` tests the hypotheses of the general note: one atom, at the origin; χ = 1 for v
and s under each operation; the inversion among the operations; h symmetric, zero between s and p, and a multiple of 1 on the three p columns.

## Functions: imported, copied, written

Nothing in `../gaproute/` was changed.

- **Imported from `../gaproute/core.py`:** `lattice`, `group`, `structure`, `exact_structure`, `characters`, `same_as_star`, `coulomb`, `shares`, `wedge_point`,
  `jacobian`, `momenta`, `chebyshev`, `Box`, `Convolver`, `gram`, `grams`, `small_forms`, `Frame`, `to_mat`, `widen`, and the rounding helpers.
- **Imported from `../gaproute/check.py`:** `gap` (helium only), `squares`, `transform`, `along`, `residual_square`, `frobenius`, `identity`, `root`, `ends`,
  `decimal`, `guess`, `field`, `load`, `save`, `shuffle`, `unshuffle`.
- **Imported from `../gaproute_projectors/bounds.py`:** the wedges, channels and h, `near_part`, `tail`, `norm2`.
- **Copied and changed:** `radial`, `tail`, `potential` (from `core.py`: the ion is an argument, and the rounding of each coefficient is tested); `density_distance` (from `check.py`: the sum over the group in two
  halves, see [below](#remarks-on-the-older-programs)); `read` and `check` (bands for atoms, ν, e, β').
- **Written:** `nonlocal_symmetry`, `degrees`, `gauss_orders`, `Potential`, `run_key`, `Store`, `at_points`, `top_level`, `frame_bounds`, `x_sizes`, `choose_x`, `values_of_x`, `integrals`; all of `taylor.py`,
  `direct.py`, `make_argon.py`. `frame_bounds` and `integrals` follow the functions of the same purpose in `check.py`, for n × n matrices.

## What an interval rests on

1. **Argon: λ₅(H(k)) ≥ β' for all k.** `energy.py` assumes it and prints this with each argon interval, together with the sha256 of the trial density from which H is
   built. `join.py` proves it; its interval rests instead on Lemmas 6' and 7, Theorem 1 of the projector note, the
   [bounds](GAP.md#bounds-in-the-code-that-are-in-no-note) and the [assumptions](GAP.md#assumptions) of the gap check, and [PROOFS.md, 8](PROOFS.md#8-the-join).
2. Theorems A and B with Lemmas 1 to 5, Propositions 1 and 3, and Theorem 2 with Lemmas 1 and 2 of the projector note: paper proofs. (Theorem 1 of that note is for the gap check, and
   its Lemma 4 only says that a smaller cutoff is not enough.)
3. The bounds of the next section.
4. python-flint/Arb encloses; Python integers are exact; int64 and float64 operations of the machine are as specified (IEEE 754, rounding to nearest, no
   flush to zero). The convolutions are products of long Python integers, without an FFT of ours. The Gram products are matrix products in numpy; they are exact if each entry is computed
   as a sum of products of the entries, in any order and with or without fused multiply-add. A fast multiplication that first adds up blocks (Strassen) is excluded.
5. Only for a run that continues: the files in the directory `--state` were written by this program, for the same data. Their name has a hash of the programs and of the name, shape, type and
   bytes of each array, but their contents are taken as they are, with the stored X. The record lists each part that was read. In the records of `results/` no part was.

The trial file (columns, frames, density) is not in this list.

## Bounds that are in the code and in no note

The [review](reading-energy.md) read these rows as they were before the repairs. It found two of them false as general statements (the sum of squares, the tail for Z < 0) and asked for longer
proofs of others, which are now in [PROOFS.md](PROOFS.md). The review was not repeated. Both [readings of the join](#who-has-read-the-join) had the repaired PROOFS.md and programs before them, but their subject was the join. The first row has its rule in the projector note as well.

| bound | where the proof is |
|---|---|
| \|V_nl − P^hP^\*\| ≤ e | above; `taylor.operator_error` |
| η: error of the Taylor coefficients from float products and from the rounding to 2⁻⁵⁶, and its sum over the monomials | [PROOFS.md, 3](PROOFS.md#3-products-of-floats-in-the-taylor-coefficients-η); `taylor.table`, `taylor.nearest` |
| float operations in η itself: a float sum z of N ≤ 10¹² squares (tested) is at least the exact sum divided by 1.01, less N · 2⁻¹⁰⁷⁵ | [PROOFS.md, 4](PROOFS.md#4-a-float-sum-of-squares); `taylor.root_of_squares` |
| the recursion for the Taylor coefficients of y^j exp(−y²/2), evaluated in balls | `taylor.taylor_1d` |
| ⟨P^ column, v\*u⟩ moves by at most ω\|P^ column\| when v\*u is rounded to 2⁻ᵂ, ω = 2^(−W−1)√rows | `taylor.overlaps` |
| Tr U\*A²U and M = U\*AU with the projectors: 2 Tr(P^\*H_loc U)ᵀh y + Tr yᵀh(P^\*P^)h y, y = P^\*U | `taylor.forms`: algebra |
| Tr U\*(A−ν)²U = Tr U\*A²U − 2ν Tr M + ν² Tr S, with M = U\*AU, not shifted by ν | `energy.at_points`: algebra |
| largest eigenvalue of an n × n ball matrix: x − A positive definite because all pivots of the elimination are positive balls | `energy.top_level` |
| the largest eigenvalue between the points of the grid of angles: (h²/8) Σ\|j\|²\|C_q\| | [PROOFS.md, 5](PROOFS.md#5-the-top-eigenvalue-between-the-points-of-the-grid); `energy.frame_bounds` |
| Σ\|V_G\| beyond the trial density for r_loc > 0, Z ≥ 0 (both tested) and any C₁, C₂, with a tested ratio of the shells | `energy.tail` |
| the distance of the densities; the integer sums over the group in two halves do not wrap | [PROOFS.md, 6](PROOFS.md#6-the-distance-of-the-densities); `energy.density_distance` |
| the counts of Gauss and Chebyshev points | [Degrees](#degrees) |
| a stored ball that is read back contains the ball that was stored | `energy.unpack` |

## For the next remake of the records

The records hold the sha256 of the programs, so a change of a program, even of a comment, asks for new records, and the fine one costs 1.8 CPU hours. These changes wait for the next time. None of them
touches the value or the proof of a printed interval or gap bound. Lines are those of the files as they are now.

| where | now | change |
|---|---|---|
| `join.py:341` | the printed width is that of the exact ends; the decimal ends are up to 2 · 10⁻¹⁴ Ry farther apart, and for some other interval they could be farther apart than the printed width | take the width from `upper_decimal` and `lower_decimal` |
| `join.py:350–352` | the pair of numbers "with v neither cut nor rounded" has no ≤ and ≥ | name w⁰ and write ≤ for λ₄ and ≥ for the gap again |
| `join.py:352` | the condition on the parts read from a state directory comes after both pairs | put it before them, since it holds for both |
| `join.py:352` | "not that of a self-consistent minimiser" | "This does not establish the gap at a self-consistent minimizer" |
| `join.py:13` | a record that cannot be written ends with code 2 "before anything is computed" | this is tested once at the start; a later failure is another case |
| `join.py:254–257`, docstring of `account` | "refused whatever its size, if the sum without it is on the wrong side" can be read as "every omission is found" | say what it does not find ([PROOFS.md, 8](PROOFS.md#8-the-join)) |
| `join.py:180` | the message "the gap half used another h" | "the ball of C Cᵀ does not meet h"; balls that meet do not prove the same h |
| `join.py:251–286` with `energy.py:646` | B₀ is taken from the energy half as one number | record 2⟨Tr(1−F)M_ν⟩ and ‖s‖²_h as well, and add up B₀ with 8ν in the join |
| `join.py:207` | the lengths are compared after the line above has found all vectors of one list in the other, in the gap half's own lattice | keep or delete; it tests little |
| `join.py:383`, `join.py:390`, `energy.py:722`, `energy.py:739` | the last write goes straight to the record, and an error there ends the run with a traceback | write another file, then rename it; on an error print the result and end with a code of its own |

## Remarks on the older programs

- `density_distance` of `../gaproute/check.py` refuses the argon frames used here with "the density is too large for its integers": its guard asks that the order of the group times the
  sum of the rounded bounds of the columns' norms is below 2⁶³. For a nearly orthonormal argon frame that sum is close to 4 · 2⁵⁶, and 48 · 4 · 2⁵⁶ is too large. It would not refuse
  every frame of four bands: four orthonormal fixed columns with the frame scaled by ½ give 7/4 in place of 4, and 48 · (7/4) · 2⁵⁶ < 2⁶³. The guard is right, and
  helium is not affected (48 · 1 and 24 · 2 fit). It is a limit of that program, not an error in it.
- `../gaproute/check.py` mixes bands and atoms in the places named in the general note; for both helium crystals the two numbers agree, so its results stand.

## Commands

    uv run pytest -q tests/test_gaproute_bands.py -n 2 --dist loadgroup        # 36 tests, about 5 minutes on a loaded machine

    # hcp helium, all of main's trial data: 10 to 12 minutes, 2.6 GiB
    uv run python -u experiments/gaproute_bands/energy.py experiments/gaproute/certificates/hcp.xz --state DIR --record OUT.json
    uv run python -u experiments/gaproute_bands/energy.py experiments/gaproute/certificates/hcp.xz --nu 1/40 --state DIR --record OUT.json

    # argon: density and columns in floats, the trial file, the interval; one thread and an empty scratch-argon/ give our file
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    uv run python -u experiments/argon_float/scf.py run ar 21 21 8
    uv run python -u experiments/argon_float/frame.py columns ar-21-21-8 19 160 4
    uv run python -u experiments/gaproute_bands/make_argon.py scratch-argon/ar-21-21-8.npz scratch-argon/columns-ar-21-21-8-19-160-4.npz \
        scratch-argon/ar-19-80-864.xz --columns 80 --degrees 8-6-4
    uv run python -u experiments/gaproute_bands/energy.py scratch-argon/ar-19-80-864.xz --gap 0.642345 --nu 0.576 \
        --state scratch-argon/state --record experiments/gaproute_bands/results/ar-coarse.json

    # argon: the gap check and the interval in one run, nothing assumed about the fifth level
    uv run python -u experiments/gaproute_bands/join.py scratch-argon/ar-19-80-864.xz --beta 0.642345 --nu 0.576 --m 2 \
        --state DIR --record experiments/gaproute_bands/results/ar-coarse-join.json
    # the same on the fine trial file ("Trial files" has its recipe): 1.8 hours of CPU
    uv run python -u experiments/gaproute_bands/join.py scratch-argon/ar-21-130-1286.xz --beta 0.642345 --nu 0.576 --m 2 \
        --degree 9 --reach 28 --state DIR --record experiments/gaproute_bands/results/ar-fine-join.json
    uv run pytest -q tests/test_gaproute_join.py                               # 62 tests, 2 to 4 minutes on a loaded machine

`join.py` ends with `PROVED` and exit code 0, or with `UNKNOWN`, the reason and exit code 1. Wrong usage, a record path that is the trial file and a record that cannot be written at the start end with exit code 2, before
anything is computed. To test the path, the program writes a short record there which says that the run did not end, and replaces it at the end. If that last write fails, for example on a full disk, the
program stops with a traceback after the computation, and the file is the short record or a part of the new one. `--help` ends with 0. A crash may leave no last line, and then nothing is proved. A run that says `PROVED` has computed every cell of the gap check; a run stops at the first cell that fails. No option switches a test off.

An interrupted run continues from `--state`: one file for each value of u of the Chebyshev and Gauss grids of each wedge, and one with X. The transforms and the searches over the angles are done again, also for wedges that were
finished, and `join.py` always starts the gap check from the beginning. What is read back is tested for its form only: X for its shape, for pairs and for finite numbers. Any X of this form and of the degree above is legal in the proof, also zero (the interval would
only be wide), and each stored Gauss slice carries the hash of the X it was made with, which has to fit. The numbers in the slices are trusted. They have to come from the same calculation: the name of the directory has hashes of the
programs and of the data, but not of the Taylor coefficients, of v or of the versions of the libraries, so do not carry a directory to another machine or installation.
For a record we take a new or empty DIR. That is our practice; the program does not ask for it. The record says which parts were read from DIR, and for our records that list is `[]`.
