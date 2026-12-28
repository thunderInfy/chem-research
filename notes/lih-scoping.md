# LiH with two occupied bands: is a certificate affordable?

**No-go.** With the method used for helium, a width of 1e-3 Ry per cell for rocksalt LiH needs a k-grid of about m = 1000 to 1160 and 70,000 to 110,000 CPU hours
[estimate]. The limit was 20 CPU h, fixed in [`PLAN.md`](../experiments/rhflih/PLAN.md) before any number. It is also far outside 20 to 100 CPU h, the range we
would have called "reachable with a better strip bound": the widest strip that any bound of this kind can give still costs about 340 CPU h
[estimate; computed at 60 Ry with the 4³ density, whose gap is about 10% too small].
The cause is the gap: 0.06 Ry in this model, against 0.72 Ry for helium.

Nothing here is a proof. [tested] means compared with a second calculation, [estimate] means a float calculation or a formula with the assumptions named below.
Primes mark equations of [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md), plain numbers those of [`rhf-local-psp.md`](rhf-local-psp.md). Energies in Ry, lengths in bohr.

## Model

Rocksalt, a = 7.72, H at the origin and Li at (a/2)(1,1,1), GTH-PADE H q1 and Li q3, two pairs per cell, no exchange or correlation, V_0 = 0, 48 operations.
**Neither pseudopotential has a nonlocal projector**: we read both entries in the CP2K file and in table I of Hartwigsen, Goedecker and Hutter (1998), so the method
covers them. Li needs C3 and C4. The new Fourier form agrees with numerical integration of the real-space form to 1e-8 [tested].

## The estimator on helium

Run first, with helium's own inputs [tested]: smallest m 38 (wanted 36 to 42), width 4.03e-4 at m = 40 (the certificate has 5.07e-4), 1661 orbits, 2.5 CPU h
(the real check took 3.1). It passes. It is somewhat optimistic in both width and time, which does not matter for the verdict.

## Ground state

DFTK 0.8.2 [estimate]; band 2 is highest and band 3 lowest at X, so the indirect and the direct gap are the same.

| k-grid | Ecut | energy per cell | top of band 2 | bottom of band 3 | gap |
|---|---|---|---|---|---|
| 4³ | 100 | −5.135940 | 0.7594 | 0.8140 | 0.0546 |
| 4³ | 200 | −5.181298 | 0.7585 | 0.8138 | 0.0553 |
| 4³ | 400 | −5.181866 | 0.7584 | 0.8138 | 0.0554 |
| 2³ | 200 | −5.107023 | 0.7930 | 0.8084 | 0.0154 |
| 8³ | 200 | −5.184917 | 0.7542 | 0.8144 | 0.0602 |
| 12³ | 200 | −5.185057 | 0.7538 | 0.8145 | **0.0607** |

Band 1 (Li 1s) lies between −1.580 and −1.564, band 2 between 0.335 and 0.754 (12³). Our own code at 4³ and 200 Ry differs from DFTK by 4e-11 in the energy and by
at most 1e-5 in the levels compared at Γ, X, L and W [tested]; the plan allowed 1e-4 and 5e-4. The gap moves by 0.0004 in the last step of the k-grid. The constants
below use our 4³ density, whose gap is 0.0053 too small, so we also give the result with the 12³ gap.

## Constants (4³ density) [estimate]

| | LiH | helium |
|---|---|---|
| 2g, with nu 0.01 below band 3 | 0.0453 | 0.708 |
| mu | 0.781 | 0.271 |
| b(a) at a = 0.25, 0.45, 0.65 (400 Ry) | 3.29, 5.53, 9.05 | 0.94, 2.20, 4.76 |
| c_w at t = 0.25, 0.5, 1, 2, 4, 8 | 0.932, 0.777, 0.667, 0.575, 0.492, 0.417 | 0.935, 0.744, 0.638, 0.550, 0.471, 0.400 |
| widest strip, 1/bohr | 0.00301 (a = 0.45) | 0.0711 |

c_w bounds an operator, so N does not enter; N = 2 multiplies A and B. The strip is 24 times narrower than helium's.

## Width and cost [estimate]

Central case. 11.9 CPU s per k-point.

| m | orbits | 4A | 2B² | width | CPU h |
|---|---|---|---|---|---|
| 810 | 1.12e7 | 1.3e-3 | 50 | 50 | 3.7e4 |
| 1041 | 2.37e7 | 2.3e-5 | 2.6e-2 | 2.8e-2 | 7.8e4 |
| **1157** | 3.25e7 | 3.3e-6 | 6.0e-4 | **1.0e-3** | **1.07e5** |
| 1273 | 4.33e7 | 4.6e-7 | 1.4e-5 | 1.2e-4 | 1.43e5 |

The density term B sets m; A is already small there.

| case | m | orbits | CPU h |
|---|---|---|---|
| low: nu at band 3 itself, half the time per point, no loss from the trial vectors | 922 | 1.65e7 | 2.7e4 |
| central, with the 12³ gap (no loss from the trial vectors) | 1015 | 2.20e7 | 7.3e4 |
| **central** | 1157 | 3.25e7 | **1.07e5** |
| high: nu 0.02 below band 3, b 5% higher, twice the time | 1537 | 7.61e7 | 5.0e5 |

All cases are above 20 CPU h by a factor of more than 1000.

## One k-point

- **Count.** 20 Ry (n ≤ 190) is enough at the four k tried, X included: the smallest margin above nu is 0.008, of the 0.010 available. The count is not the problem.
- **Trial vectors.** <u−l> over 2³ points is 1.3e-7 at 600 Ry, 1.4e-8 at 700, 1.8e-9 at 800 (43,930 plane waves). The small g makes (9)' multiply it by 2.8e4,
  so 800 Ry is needed; 600 Ry is not enough at any m.
- **Measured** CPU s per k at 800 Ry: trial vectors 4.7, two exact residuals 4.1, two densities 2.0, one exact count with a rank-2 lift 1.0.
- **Assumed**: the form of (6) and (8) for two bands (losses of the bands add, with the larger u in both denominators; a rank-2 lift). The arithmetic is timed in our own
  rehearsal, not in a checker. The block forms being written elsewhere may differ.

## What decides it

**The gap.** For 20 CPU h we need m ≤ 63. With b unchanged that takes 2g ≥ 0.75, 16 times what LiH has. No b helps enough: even b = 0 does not reach it with
this gap. b can in fact never be below minus the Li 1s level at Γ, whatever a is; that level gives 1.58 [estimate]. With that value and a = 1, better than any bound of this form can do, m = 410 and 4,800 CPU h.

## What the two improvements would gain [estimate]

| change | m | CPU h |
|---|---|---|
| mesh of counts infinitely fine (h = 0) | 1096 | 9.1e4 |
| (i) widest possible strip at real mu, 0.0197 instead of 0.0030, and h = 0 | 168 | 340 |
| (ii) a local gap at each k₀ | 1142 | 1.03e5 |
| (ii) with h = 0 | 1096 | 9.1e4 |
| (i) and (ii) together | 168 | 340 |

- **(i)** gains a factor of about 300 and is still a no-go. It is a limit, not a plan: it has no slack, and a count at complex k costs more than the 11.9 s we used.
- **(ii)** gains nothing, because both band edges are at X. (Its small difference from the central case is the loss of the trial vectors, left out here.) At the other seven points of
  the 4³ grid the widest strip is 0.10 or more, but the shift must be the same for all k in the aliasing sum, so X decides.

So for this crystal a better strip bound is not enough. It would take a grid argument that treats the neighbourhood of X separately, which we have not worked out.

## Least certain

1. The two-band forms of (6) and (8), assumed above. They enter the time per point, not m. A factor of 1000 is not hidden there.
2. The strip limit in (i) was computed at 60 Ry, on the k of the 4³ grid, in 13 directions, with the 4³ density. The gap at 12³ is 10% larger, so 340 CPU h may be too
   high; we did not repeat it.
3. b(a) changes by more than 1% from 200 to 400 Ry for a ≥ 0.85, outside the plan's criterion. The widest strip is at a = 0.45, where the change is 0.07%.
4. The density term falls by a factor of 40 from m = 1041 to 1157, so m is well determined, but only as far as the bound (8)' itself: the true grid error is far smaller
   (the energies of 8³ and 12³ differ by 1.4e-4). The cost comes from what we can prove.
5. The gap is that of the reduced Hartree-Fock model, not of real LiH.
6. Not included in the width: the cut tail of V and the mismatch of the densities. Both would make it larger.

## Sources read

- CP2K, `data/GTH_POTENTIALS`, branch master, read 2026-12-28, https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS.
- Hartwigsen, Goedecker and Hutter (1998), arXiv:cond-mat/9803286v1: formula (5) and table I.
- Lattice constant 4.0856 Å: Smith and Leider (1968), J. Appl. Crystallogr. 1, 246. **Not read**; the value is from table 1 of Barrera et al. (2005), Chem. Phys. 317, 119, read.

Numbers: [`results.toml`](../experiments/rhflih/results.toml) and [`dftk/results.toml`](../experiments/rhflih/dftk/results.toml). Commands: head of
[`estimate.py`](../experiments/rhflih/estimate.py) and of `dftk/run.jl`. Test: `tests/test_rhflih.py`.
