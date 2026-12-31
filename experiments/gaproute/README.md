# The gap route: narrow intervals for the helium crystals, rounding included

Functional: definition (C) of `notes/theorems.md` (reduced Hartree-Fock, local GTH pseudopotential, no exchange, no correlation, all
k-points). Theorem and proof: `notes/gap-route.md`. The idea and the float solution come from a blind run (see the note, section 1);
the proof there is ours in notation, theirs in substance.

## State

All four stages are done (31 December 2026). Every end below is proved with rounding by `check.py` (E) or follows from the two records
and the ion-ion balls by exact fractions (d). Electrons only, Ry per primitive cell:

| | interval | width per atom | CPU | memory |
|---|---|---|---|---|
| E(fcc) | −1.40582179996821 ≤ E ≤ −1.40582178656702 | 0.0134 µRy | 288 s | 0.85 GB |
| E(hcp) | −2.81185848654409 ≤ E ≤ −2.81185843609208 | 0.0252 µRy | 570 s | 2.56 GB |
| d = e(fcc) − e(hcp), with ions | 9.22706 ≤ d ≤ 9.26570 µRy per atom | 0.0386 µRy | seconds | |

The intervals overlap those of T7b, T7c, T8a, T8b and T9c, and those of the blind run (floats: d in [9.2399, 9.2423]).

Nearly all of the width is the term 2R/(δ(1−ε)) of the lower end. R is larger here than in the blind run (8.8e-10 against 5.4e-11 for
fcc, 3.3e-9 against 1.1e-10 for hcp) because the trial frame has a smaller sphere (radius 37 for fcc, 36 for hcp), fewer columns and lower
degrees. A larger frame narrows the intervals, for memory and time.

## Files

| file | trusted? | what |
|---|---|---|
| `core.py` | yes | lattices, V and Hartree factor in balls, symmetry test, exact convolutions and Gram matrices, tail |
| `check.py` | yes | the checker: (H1) gap, (H2), (H3), integrals, density, the interval |
| `make.py` | no | makes a certificate from the float solution of the blind run |
| `difference.py` | yes, for d only | d = e(fcc) − e(hcp) from the two records and `experiments/fcchcp/ion_balls.py`; overlaps with older intervals |
| `certificates/{fcc,hcp}.xz` | no | the certificates: integers and dyadic floats |
| `results/{fcc,hcp}.json` | output | records of check.py: exact ends, constants, hashes of certificate and programs, CPU time, memory |

A record carries the hashes of `check.py` and `core.py`. **After any change of these two files both checks must be run again**;
`difference.py` and the tests refuse a record of other programs.

## Commands

    uv run experiments/gaproute/check.py experiments/gaproute/certificates/fcc.xz --record experiments/gaproute/results/fcc.json
    uv run experiments/gaproute/check.py experiments/gaproute/certificates/hcp.xz --record experiments/gaproute/results/hcp.json
    uv run experiments/gaproute/difference.py
    uv run pytest -q tests/test_gaproute.py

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
| Hartree factor 2 too large | the checker: no band is negative any more, (H3) fails |
| Hartree factor ½ | the checker does **not**: it proves an interval for another functional. The comparison with `experiments/onestate/evaluator.py` does (about 1 Ry per atom) |
| part of v∗𝒰 outside the sphere dropped | the checker does **not**: it prints an interval that is too narrow. The comparison with a direct product at one k does |
| a trial coefficient changed | nothing has to: the statement stays true, and the interval is wider |
| β above the second band | the checker: the gap matrix is not positive |
| a wedge left out | the checker: the volumes do not fill a cell |
| s with a wrong charge | nothing, and it does not matter: s₀ does not occur in the theorem and is not in the certificate. s times 1.01 widens the interval |
| one coefficient of v changed on part of a star | the checker: symmetry test in integers |

So the two errors that the checker cannot see are errors of the program, not of a certificate, and the tests are what guards against them.

## What is still trusted

The proof in the note; `core.py` and `check.py`; python-flint (arb balls, `fmpz` products); Python and numpy integers. Large Gram
matrices are float64 matrix products of integers cut into pieces so small that every partial sum is an exact float64; the results are tested
again modulo 2^64. Otherwise floating-point linear algebra (numpy) supplies guesses only: Cholesky factors, X of Lemma 6 and Z of the density
are verified afterwards.

Shared with the older route (T7 to T9): nothing in `core.py` or `check.py`. The definition of the functional is the same text, typed
again. The tests use `experiments/onestate/evaluator.py`, and `difference.py` uses the ion-ion balls of the older route, so the overlap for d
does not test the ion-ion energy.
