# The gap route: narrow intervals for the helium crystals, rounding included

Functional: definition (C) of `notes/theorems.md` (reduced Hartree-Fock helium, local GTH pseudopotential, no exchange, no correlation,
fixed lattices, all k-points). It is a statement about this model, not about real helium. Theorem and proof: `notes/gap-route.md`. The idea
and the float solution come from a blind run (see the note, section 1); the proof there is ours in notation, theirs in substance.

## State

31 December 2026. An earlier version of the checker could accept a certificate that breaks the symmetry it assumes ("The attack" below). It
is repaired. Two refusals were added after a second test ("The second test" below), and both checks were run again with the programs as
they are now. The table is from these runs; the exact ends are the same fractions as before the two refusals. The ends of E are proved by
`check.py`, rounding included, given what is listed under "What is still trusted"; d follows from the two records and the ion-ion balls by
exact fractions. Electrons only, Ry per primitive cell:

| | interval | width per atom | CPU | memory |
|---|---|---|---|---|
| E(fcc) | −1.40582179996821 ≤ E ≤ −1.40582178656702 | 0.0134 µRy | 295 s | 0.85 GB |
| E(hcp) | −2.81185848654409 ≤ E ≤ −2.81185843609208 | 0.0252 µRy | 604 s | 2.56 GB |
| d = e(fcc) − e(hcp), with ions | 9.22706 ≤ d ≤ 9.26570 µRy per atom | 0.0386 µRy | seconds | |

The intervals overlap those of T7b, T7c, T8a, T8b and T9c, and those of the blind run (floats: d in [9.2399, 9.2423]).

Nearly all of the width is the term 2R/(δ(1−ε)) of the lower end. R is larger here than in the blind run (8.8e-10 against 5.4e-11 for
fcc, 3.3e-9 against 1.1e-10 for hcp) because the trial frame has a smaller sphere (radius 37 for fcc, 36 for hcp), fewer columns and lower
degrees. A larger frame narrows the intervals, for memory and time.

## Files

| file | trusted? | what |
|---|---|---|
| `core.py` | yes | lattices, V and Hartree factor in balls, symmetry test, exact convolutions and Gram matrices, tail |
| `check.py` | yes | the checker: format of the certificate, (H1) gap, (H2), (H3), integrals, density, the interval |
| `make.py` | no | makes a certificate from the float solution of the blind run |
| `wedges.py` | not used by the checker | certifies in integers and fractions that the wedges and their images under the matrices T fill the zone once; `tests/test_gaproute_wedges.py` runs it |
| `difference.py` | yes, for d only | d = e(fcc) − e(hcp) from the two records and `experiments/fcchcp/ion_balls.py`; overlaps with older intervals |
| `certificates/{fcc,hcp}.xz` | no | the certificates: integers and dyadic floats |
| `results/{fcc,hcp}.json` | output | records of check.py: exact ends, constants, hashes of certificate and programs, CPU time, memory |
| `attack.md` | no | the report of the reader who attacked proof and checker, unchanged; it is about the programs before the repair |
| `attack2.md` | no | the report of the second test, unchanged; it is about the repaired programs before the two refusals |

**A record is trusted, not proved.** It holds the ends that a run of `check.py` printed, with the hashes of `check.py`, `core.py` and the
certificate. `difference.py` and the tests refuse a record whose hashes or decimals do not fit. That finds an accident, for example a program
edited after the run. It does not find a forgery: anybody can compute the hashes and write other ends next to them. The proof is the run of
`check.py`. `difference.py --rerun` runs both checks and compares the exact fractions with the records. After any change of `check.py` or
`core.py` both checks must be run again.

## Commands

    uv run experiments/gaproute/check.py experiments/gaproute/certificates/fcc.xz --record experiments/gaproute/results/fcc.json
    uv run experiments/gaproute/check.py experiments/gaproute/certificates/hcp.xz --record experiments/gaproute/results/hcp.json
    uv run experiments/gaproute/difference.py
    uv run experiments/gaproute/difference.py --rerun
    uv run experiments/gaproute/wedges.py
    uv run pytest -q tests/test_gaproute.py

`check.py` ends with 0 if the interval is proved, with 1 if not ("NOT PROVED: reason", also for a malformed file), with 2 for wrong usage
or a missing file. An error of the program ends with a traceback, and also with 1.

The certificates were made with

    uv run experiments/gaproute/make.py fcc BLIND_DIR fcc.xz --radius 37 --cutoff 40 --columns 46 --degrees 10 8 6
    uv run experiments/gaproute/make.py hcp BLIND_DIR hcp.xz --radius 36 --cutoff 40 --columns 92 --degrees 8 6 5

and those of the tests (`tests/data/gaproute-*-small.xz`) with `--radius 11 --cutoff 20 --columns 16 --degrees 5 4 3` (fcc) and
`--radius 10 --cutoff 18 --columns 16 --degrees 4 3 3` (hcp).

BLIND_DIR is the working directory of the blind run (not in the repo: 54 and 208 MB of floats). Without it the certificates cannot be made
again with `make.py`, but they can be checked, and any other solver may supply one.

## What notices which error

| error made on purpose | noticed by |
|---|---|
| Hartree term in v 2 times too large | the checker: its bound for (H3) fails. That is all it shows; it does not say where the bands are |
| Hartree term in v ½ as large | the checker does **not**: it goes through with a wrong operator. The comparison with `experiments/onestate/evaluator.py` does (more than 1 Ry) |
| part of v∗𝒰 outside the sphere dropped | the checker does **not**: its interval is then too narrow. The comparison with a direct product, at one k of the first wedge, does, and so does the comparison of the Gram matrices with dense ones |
| a trial coefficient changed | nothing has to: the statement stays true, and the interval is wider |
| β = 1 Ry, above level n+1 (the second for fcc, the third for hcp) | the checker: the gap matrix is not positive |
| a wedge left out | the checker: the volumes do not fill a cell |
| a wedge in the wrong place, with the right volume | the checker does **not**. `wedges.py` does: two images overlap. Lemmas 4 and 5 of the note are a second proof that the wedges are the right ones |
| s with a wrong charge | nothing, and it does not matter: s₀ does not occur in the theorem and is not in the certificate. s times 1.01 widens the interval |
| a coefficient of v or s that does not fit its star: wrong sign, wrong size, not 0 where it must be, different at −G | the checker: every value is compared with that of its star in Python integers |

The Hartree switch of the tests changes only the product h·s inside v, not ‖·‖_h, so it stands for one wrong line and not for another
functional. With any of these switches the program prints "nothing is proved" and gives no ends.

The table is a sample. Three of its errors pass the checker, and there are others: a wrong constant in V, in the tail or in the density would be
an error of the program too, which no certificate can show. The tests compare the potential, the energy of one trial state per crystal, the
convolutions, the Gram matrices and the tail with other code, on small inputs. For the potential, the Coulomb factor and the tail there is
also a comparison at every reciprocal vector of the full certificates, with a program written from definition (C) without our code
([`experiments/gaproute_operator`](../gaproute_operator/README.md)): they agree. It does not cover an error in (C) or in the two crystal
settings, which both programs share. What `check.py` does after that, from the integrals to W(k) and the loss of the mesh, was compared with
another such program on three small random inputs per crystal ([`experiments/gaproute_steps`](../gaproute_steps/README.md)): they agree too.
The wedges and the formula of W were given to that program, and it was not asked for the step from B₀, q, R, δ, a and c_K to the two ends.

- *The wedges* are certified by `wedges.py`, which reads the wedges and the matrices T that the checker uses. It says nothing about v, s or H(k).
- *The last step* is tested by [`tests/test_gaproute_ends.py`](../../tests/test_gaproute_ends.py): `check.check()` runs as it is on chosen numbers,
  three sets per crystal, and its two ends agree with Theorems A and B in exact fractions. The team that wrote the program wrote this test. It
  says nothing about the numbers that go in.
- *The formula of W* (Lemma 6) is tested by [`tests/test_gaproute_lemma6.py`](../../tests/test_gaproute_lemma6.py), a test of our own, against the
  operator on small matrices. In exact fractions f∗Wf is the minimum of the form of H − β + ½TT∗ over f_I and f_Q where every estimate of the lemma
  is an equality, and is never above it in 48 cases with any X. For both crystals, with small random v, W of `check.gap()` is the W written from the
  text of the lemma, and where W ≥ 0 at most n levels of H(k) in a large finite box are below β; that is a necessary condition only, because the
  levels in a box lie above those of H. The proof of the lemma has been read only.
- *The other lemmas and Theorems A and B* themselves have been checked by reading only.

## What is still trusted

- The proof in the note.
- `core.py` and `check.py`, by reading and by the comparisons on small or chosen inputs named above. Lattices, wedges and matrices of the
  symmetry are typed in `core.py`. The checker tests the volumes and the metric; that the wedges and their images fill the zone is certified
  by `wedges.py`, apart from the checker.
- FLINT through python-flint: arb balls and `fmpz` products.
- Python integers, and numpy: its int64 arithmetic within the ranges that the programs test, its indexing, sorting and reading of files.
- The matrix product of numpy (BLAS) in `core.gram`. The factors are float64 matrices of integers of size at most 2²⁰, and at most 2¹³
  products are summed, so every partial sum is an integer of size at most 2⁵³ and is exact, **if** the library computes with ordinary
  binary64 products and sums, in any order. The test modulo 2⁶⁴ afterwards is a safeguard, not the proof.
- For d, `experiments/fcchcp/ion_balls.py` with what it rests on (`notes/ion-ion.md`), and the records, unless `--rerun` is used.

Other floating-point linear algebra supplies guesses only, each verified afterwards in balls or integers: the Cholesky factors, X of Lemma 6, Z
of the density, and, since the repair, the product 𝒰Z: its distance from the integers used is computed exactly.

**Known limitation: some valid data is refused.** For hcp the program looks for the signs ("character") under which s keeps its symmetry, and
takes the first of two that fits. If s is not zero, but is zero on every star with odd g₃, both fit; v needs the other one on some operations,
and the file is refused with "s and v differ in symmetry". The report of the second test has an example, with s on one star. This refuses data that has the symmetry; it does
not accept data without it. Our certificates are not of this kind, and we left the program as it is.

Shared with the older route (T7 to T9): nothing in `core.py` or `check.py`. The definition of the functional is the same text, typed
again. The tests use `experiments/onestate/evaluator.py`, and `difference.py` uses the ion-ion balls of the older route, so the overlap for d
does not test the ion-ion energy.

## The attack

A clean-room Codex session (gpt-6.3-astra) got the note, the programs, the small certificates and the records, and the task to break them. It
did not have the full certificates. Its report is `attack.md`, sha256
`360d5fdcb463ff6978417198fcf780138a4734f80e5dd453d4c3b9f06ab27783`. Line numbers in it are those of the programs before the repair (sha256
`a8715dd5…` for `core.py`, `bf0c8165…` for `check.py`, both in the git history of this directory).

**What it found.** The variational proof is sound. The checker was not: in int64, −(−2⁶³) = −2⁶³. So a star of s with this value kept one sign
where the symmetry of hcp asks for two, and the symmetry test, which multiplied by the sign in the same way, repeated the error. The reader
computed that such a file should be accepted with an upper end near −2.991 Ry, below the energy, but could not run the checker.

**What we measured.** We edited the small hcp certificate as the report says and ran the old `check.py`, without any switch. It ended with 0 and
printed

    PROVED, rounding included: -296.15159284616783 <= E(hcp) <= -2.99073801606987 Ry per primitive cell

The upper end is 0.179 Ry below the lower end in the table above: **the old checker accepted a false statement.** The repaired checker
answers "NOT PROVED: s is too large" to the same file and ends with 1.

**The two certificates used here do not have the defect.** The largest |s_G| is 1.121 in fcc and 2.241 in hcp, in units 2⁻⁵⁶ about 8.1e16 and
1.6e17 against 9.2e18 = 2⁶³. All coefficients are inside the ranges that the repaired programs ask for. The runs with the repaired programs
gave the same exact lower ends as before. The exact upper ends moved down, by 1.1e-15 Ry in both crystals; the decimals printed are the
same. The reason is a, the bound of ‖σ−s‖_h: the rounding error of 𝒰Z was bounded in advance and is now measured, and is smaller (a from
8.589e-7 to 8.577e-7 in fcc, from 3.090e-7 to 3.055e-7 in hcp).

| finding | what was done |
|---|---|
| signs of s and v wrap at −2⁶³ | \|s\| and \|v\| below 2⁶² before anything is multiplied; every stored s_G and v_G compared with the value and sign of its star in Python integers, zeros and −G included |
| the attack was not run end to end | run on the old programs, see above |
| the full certificates and the original ion-ion program were not given to the reader | not repairable afterwards. Both checks were run again. The reader's own ion-ion energies lie inside the intervals of `ion_balls.py` |
| record checks do not bind the ends to the programs | said here and in `difference.py`; `--rerun`; the exact set of programs, the crystal, the order of the ends, the decimals and the hash of the certificate file are tested |
| the density used a floating-point product and int64 sums without a proven range | the distance b − 𝒰Z is computed in exact integers; the range is tested before each cast and each sum |
| the file could hold values that wrap or raise an exception | type, shape and range of every field tested before use; no value may leave its range by the shift; a file that cannot be decoded gives "NOT PROVED" |
| hypotheses missing in the note | v₀ = θ₀ = 0, s and v real and even, and the symmetry of s stated |
| cut-off of the lattice with a float square root; sign of the structure factor by a small ball | `math.isqrt`; an exact table of the values |
| test switches printed an interval | they print "nothing is proved" |
| the README said more about the tests than they show | "What notices which error" rewritten; the volume test is not a proof of the wedges |
| the test modulo 2⁶⁴ was given too small a chance of failure | called a safeguard; the bound 2⁴⁰·2¹³ = 2⁵³ is the proof |

`tests/test_gaproute.py` has cases for the repairs of the signs, the ranges, the file format, the density, the switches and the records. The
change to `math.isqrt` has no case of its own: it changes no result.

## The second test

A clean-room session with a model of another family than the one that wrote the programs got the repaired programs, both full certificates,
the small ones and the notes, and could run them. Its report is `attack2.md`. It found no false interval.

- It ran the command line 53 times: 10 files accepted, 42 refused, 1 crash without an interval. Each accepted interval contains the one in the
  table above or is equal to it.
- It ran both full certificates again and got the same decimals.
- It violated each of (H1) to (H4) on purpose, with witnesses computed apart from the checker's decision. Each file was refused.
- It wrote the potential and the Coulomb factors from definition (C) without our code. At the 12 reciprocal vectors compared, they differ from
  those of `core.py` by at most 8.3e-40 Ry (V) and 3.4e-39 (Coulomb factor), in both crystals. The energy of one explicit trial state per
  crystal, 2.753052025836023 Ry for fcc and 3.404627242736874 Ry for hcp, agrees to 3e-32 Ry with the potential and Coulomb factors of
  `core.py` and the same density. With the density of the checker too, its value is above that energy by at most 2.5e-13 Ry.

It did not compute the ground energies, and did not check the infinite-dimensional proofs, the tiling of the zone, the tail of the potential,
the ion energies or d. It did not audit NumPy, BLAS or FLINT, and did not run the tests of this repository. The potential at the other
vectors, and the tail, were compared later with another program ([`experiments/gaproute_operator`](../gaproute_operator/README.md)), and the
steps after the operator with a third ([`experiments/gaproute_steps`](../gaproute_steps/README.md)). The tiling of the zone was certified later
by `wedges.py`.

| finding | what was done |
|---|---|
| an fcc file with nq = 1 has no nonzero vector of the potential and ended in a traceback | refused: "no nonzero vector of the potential: nq is too small" |
| a file with two entries of one name was read with the last one | refused: "two entries of one name". One of the 10 accepted files was of this kind |
| the choice of the signs refuses some data that has the symmetry | nothing changed; see the known limitation above |

## Who has read what

- *The proof* (sections 1 to 5 of the note): once by us and once by the session of the first attack.
- *The programs before the repair:* `core.py` line by line and `check.py` once by us, and both by that session, which could not run them.
- *The repaired programs:* two readings, both by the team that wrote them. One of us read what the repair changed in `core.py`, `check.py`,
  `difference.py` and the tests, worked out by hand the integer bounds of the Gram sums, the shift of u and `residual_square`, and ran the
  repaired checker on the false certificate: "NOT PROVED: s is too large", exit 1. Another read the three programs and the tests in full, but
  not Theorem 10, its proof or the texts, and did not run the test suite. That reader's own tests: `residual_square` at the ends of its
  range equals Python integers; the density sums agree in 20 accepted cases and are refused above the bound; a wrong s in one star was
  refused 400 of 400 times, a wrong u 480 of 480. Neither found an error.
- *The repaired programs, run:* the second test above, by a model.

Both readings and the second test are of the programs before the two refusals (sha256 `31e92c31…` for `core.py`, `9dbdf4eb…` for `check.py`).
The change since then is two conditions that refuse a file and alter no number; each has a test, and only their author has read them. No person
outside the team has read the proof or the programs.
