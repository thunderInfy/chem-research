# Gap conditions for the ground state with LDA exchange: float study

Companion of `notes/lda-lower-bound.md`. Nothing here is a proof.

## Expectation, written before the first run

All in Ry, exchange only, one number nu for all k. "Local margin" is min over k of the lowest level of
Q(H - (8/9) c rho^(1/3))Q minus the top of the occupied bands; "global margin" is the same with a share s of the kinetic
energy and the potential U_s of the note subtracted, and with the price of the occupied states added.

| crystal | gap | local margin | global margin | reason |
|---|---|---|---|---|
| fcc helium | 1.1 to 1.2 | about +0.8, passes | about +0.2, uncertain in sign | the mean of rho^(1/3) is at most 0.27, so the shift is at most 0.35 |
| fcc argon | 0.6 | about +0.2, probably passes | negative | the mean of rho^(1/3) is at most 0.32; the kinetic share costs more than what is left |
| diamond | 0.30 | about -0.3, fails | negative | rho^(1/3) is about 0.45 everywhere, so the shift is about 0.6 |

## Result

Ry, floats, no error control. Exchange only, GTH pseudopotentials, self-consistent density. Details in `results.json`.

| run | gap | local margin | global margin, Theorem 1 | margin, Theorem 3 |
|---|---|---|---|---|
| fcc helium, 30 Ry, 4x4x4 | 1.114 | **+0.861** | -0.161 | **+0.078** |
| fcc helium, 20 Ry, 4x4x4 (6x6x6) | 1.062 | **+0.828** | -0.134 | +0.092 (+0.089) |
| fcc argon, 15 Ry, 4x4x4 | 0.620 | **+0.327** | -0.380 | -0.315 |
| fcc argon, 20 Ry, 4x4x4 | 0.595 | **+0.303** | -0.407 | not tried |
| diamond, 15 Ry, 4x4x4 | 0.143 | **-0.460** | -1.383 | not tried |
| diamond, 25 Ry, 4x4x4 | 0.274 | **-0.343** | -1.419 | not tried |

Largest eigenvalue of the response condition (stable to second order below 1), exchange alone / with Hartree, 2x2x2:
helium 0.260 / 0.060, diamond 0.459 / 0.030, argon 0.275 / 0.113.

Against the expectation: the three local margins have the expected sign and size. Helium's global margin does not: about
+0.2 was expected and -0.161 found. Theorem 3 (`filling.py`) and `radius` were written **after** that result. They are not in
the expectation, and helium's positive value there is not a confirmed prediction.

## Expectation for the run with the proved kinetic constant, written before it (2 January 2027)

One run: Theorem 3, fcc helium, 20 Ry, 4x4x4, with K_weak = (3/7)(3/10)(3 pi^2)^(2/3) = 1.2305 Ha (proved in section 3 of the
note) in place of the imported 2.2350 Ha. Shares 0.3 and 0.35 are added to 0.16, 0.2 and 0.25, because a smaller constant moves
the best share up. Estimated from the saved margins of Theorem 1 at each share and the change of U_s at the mean of rho^(1/3):
the best share is about 0.25 to 0.3 and the margin falls by about 0.3 Ry. So we expect **about -0.25 Ry, between -0.15 and -0.35:
it fails**, where the imported constant gave +0.092.

**Result: -0.222 Ry, at n = 0.01.** It fails, as expected. G(n)/n is negative at every n tested: -0.207 as n goes to 0, -0.067 at
n = 1. The best share is 0.25 to 0.3, inside the range tried. M = 4.05, as in the run with the imported constant.

The other tables do not change with the repair of the note: the programs compute the imported constant from its formula in
full precision (2.23508... Ha) and never use the rounded 2.2351 that the note had printed.

A blind attack on sections 1 to 11 of the note, as they were then, by another model is in `attack.md`, with its manifest `attack.md.clean.json` (local paths shortened).

A second blind attack, on the whole note, is in `attack2.md`, unchanged (sha256 `ddd8a2712a74e75b...`, the `output_sha256` of its
manifest `attack2.md.clean.json`, in which local paths are shortened and one internal field is left out). Model gpt-6.3-astra, effort
xhigh, 2 January 2027, no web. **Its line numbers** refer to the copy it was given, `lda-lower-bound.md` with sha256
`a0ef18212b675a010d0aef284878813920e8fddbbbf78fffaaaa96af649c59b8`. That copy is the note of commit `65e0bb2` with the status line
shortened, the text of section 11 left out and one sentence on the status removed from section 12. Outside section 11 its line n is line
n of `git show 65e0bb2:notes/lda-lower-bound.md`, not of the repaired note. The two scripts printed in the report are, in readable
form, in `tests/test_lda_attack2.py`.

A third blind attack is in `attack3.md`, unchanged (sha256 `9bb9ed17dc7d54ce...`, the `output_sha256` of `attack3.md.clean.json`, with
the same omissions). Same model and effort, 2 January 2027, no web. It was asked to read the passages changed by the repair that followed
the second attack, not the whole note. **Its line numbers** refer to the copy it was given, `lda-lower-bound.md` with sha256
`0b9c773dbe727225b29b924db4ba7b2243eeacb27ca27144a250719d7970c4a4`: the note of commit `99c6e44` with the status line shortened and the
text of section 11 left out. Outside section 11 its line n is line n of `git show 99c6e44:notes/lda-lower-bound.md`.

## Commands

One process, one thread, nice 19. Runs at 50 Ry (helium), 40 Ry (diamond) and 30 Ry (argon) were stopped unfinished.
All write to `results.json`, except the first and the last, which print.

    uv run experiments/lda_modified_gap/inequality.py 2000 1        # the inequalities on random states
    experiments/lda_modified_gap/run.sh                             # every run of the tables above
    uv run experiments/lda_modified_gap/filling.py he-fcc 30 4      # Theorem 3; also he-fcc 20 4, he-fcc 20 6, ar 15 4
    uv run experiments/lda_modified_gap/filling.py he-fcc 20 4 weak # the same with the proved kinetic constant
    uv run experiments/lda_modified_gap/study.py radius he-fcc 30 4 # n_0 of Theorem 2; needs the two entries he-fcc 30 4
    uv run experiments/lda_modified_gap/correlation.py              # the class of section 9 of the note

Random states, 2000 samples, seed 1: largest violation of any inequality 6.6e-14, which is rounding.
The test `tests/test_lda_modified_gap.py` repeats this with 300 samples and checks that a price set too small is caught.
