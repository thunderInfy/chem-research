# Plan: two levels of the helium model with our operator in DFTK

Written and committed before any new level was computed. Later changes, if any, are listed at the end with their reason.

**What was known beforehand.** `../kpoint.py` encloses the lowest level lambda_1 of H(k) = |−i∇ + k|² + W. The levels that DFTK gave in the run `k8_E350`
of `results.toml` lie below both of our intervals for the same k. We noticed this after the comparison of the energies was finished and written up.

| k, 2π/a | our interval, Ry | DFTK, Ry | below the lower end by about |
|---|---|---|---|
| (1, ½, 0) | [−0.083255048, −0.083254414] | −0.083255067 | 1.9e-8 |
| L = (½, ½, ½) | [−0.141219125, −0.141218561] | −0.141219148 | 2.3e-8 |

The operators differ in two ways. Our density is the rho of the certificate, DFTK's is its own self-consistent one. Our W has no coefficients beyond
|G| = 30 bohr⁻¹ (|G|² ≤ 1248 in units (2π/a)²), DFTK's has. A finite plane-wave cutoff can only raise DFTK's level, so it does not explain the sign. That the
two differences explain it is a guess.

**Question.** With the same W, does DFTK's lambda_1 lie in our intervals? And how much does each of the two differences move the levels?

**The potentials.** Everything is taken from DFTK's own terms AtomicLocal and Hartree, for a given density. "Cut" means that the coefficients of their sum with
|G|² > 1248 are set to zero. The sum is then given to DFTK as an external potential on the same FFT grid.

| variant | density | W | Ecut, Ha |
|---|---|---|---|
| A, our operator | certificate | cut | 300, 350 |
| B | certificate | not cut | 300, 350 |
| C | DFTK, 8³ grid, 350 Ha | cut | 350 |
| D, as in `results.toml` | DFTK, 8³ grid, 350 Ha | not cut | 350 |

D is computed again because the old run asked the eigensolver for a residual of 1e-8 Ha only, and that alone does not exclude an error of 2e-8 Ry.

**Same operator?** For A, the coefficients of the potential on DFTK's grid, transformed back from real space, are compared with the W of `kpoint.py`, which
Python writes to a file: the largest difference, the sum d of the absolute differences over the whole grid, and G = 0 on its own. d bounds the norm of the difference of the two
operators, so also the shift of a level. If d is above 1e-9 Ry the operators are not the same, and there is no verdict until the reason is found. The product
of W with a wave has to be exact for this W: the FFT grid must hold all differences of two plane waves of the basis, and we check its size.

**Errors of a level of A**, in Ry:

- s, eigensolver and rounding: 2 · (residual norm in Ha that DFTK reports) + 1e-11 + d. We ask for a residual of 1e-10 Ha. Rounding is an estimate: the norm of H is about 700 Ry, times 2.2e-16 is 1.5e-13, and 1e-11 leaves room for the sums.
- c, cutoff: |lambda(350) − lambda(300)|. An estimate. The error has a sign: the level at a finite cutoff is too high.

**Verdict.** [l, ū] is the interval of `check.py trial` for the certificate, with all its digits. For each of the two points and for both cutoffs:

    l − s  ≤  lambda_DFTK  ≤  ū + s + c.

If this holds four times, the comparison PASSES, otherwise it FAILS. If it fails we report that and stop; nothing is tuned until it passes.

**The split**, at 350 Ha, for each point: the total D − A; the density alone, C − A; the part beyond the cutoff alone, B − A; and what is left, D − C − B + A. For each
the mean over the two points, which a constant shift would give, and half the difference of the two points. The distance to the end of our interval is not a measure of any cause, since the
interval is about 6e-7 wide. If A lies in the interval and D does not, the two differences are the reason, since nothing else changes between A and D.

**Negative controls**, with A at 350 Ha. Both must FAIL the rule at both points:

- W_0 = −1e-6 Ry instead of 0. The level must drop by 1e-6 Ry, more than the width of an interval, so it ends below l.
- The Hartree part of W times 1 + 1e-5. The mean of this part in a level is of the order of 1 Ry, so we expect about +1e-5 Ry, above ū.

**Limits.** One thread, one self-consistent run (about 5 minutes, 4 GB). Results go to `levels.toml`; `run.jl` and `results.toml` stay as they are.

**Changes after this plan was committed**, before any level was computed: the self-consistent run and the runs with our density are two processes at the
same time, with one thread each, to save time. Nothing else in the plan changes.

**Change after the levels of A and B at 300 Ha and of A at 350 Ha had been seen.** The residual norm that DFTK reports was exactly 0 at (1, ½, 0). The solver
leaves a 0 there for a vector that converged some steps before the last one. So we compute the norm of Hψ − λψ in Ha ourselves and use it in s. This can only make
s larger at that point; the rule is the same. All runs with our density were made again with this change, and only these are in `levels.toml`.
