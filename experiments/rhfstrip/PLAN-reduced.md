# Plan: hcp helium again, with the forced zeros left out of c_w

Written 2026-12-29, before any c_w, strip, grid or cost of this repetition was computed. Changes go at the end, dated.

## Question
[`results.toml`](results.toml) has 22 × 22 × 13, 364 orbits and 3.9 CPU h (3.3 to 6.8) for hcp helium. It used the c_w of all G ≠ 0. (Z22) of
[`nband-zone.md`](../../notes/nband-zone.md) allows the c_w without the forced zeros, about half as large. What does the grid cost then?

## Steps
1. **Control.** The old low, central and high rows come back with the old c_w and the unchanged code of `estimate.py`: same grids, hours and widths to 1 %.
   If they do not, nothing else is reported before the reason is known.
2. **c_w only.** The same code, the same sample of k0, the same search over rel, t and four ratios m3/m1, with the reduced c_w in place of the old one.
3. **The search widened:** more values of t and rel, since the disk |c| ≤ rel/c_w is now larger for the same rel. Every choice is valid, so this can only gain.
4. **All orbits.** At every orbit of the grid that the central case of step 3 ends with, and at K (both corners) and H: the band data, the strip with rel = 0 and
   with the chosen rel and t, and the interval of mu for both. If the smallest strip is below the one of the sample, the central estimate is repeated with the
   points of the whole grid in place of the sample, and that is the central number.

**c_w.** At each orbit of the grid in question, and the largest is taken: the finite sum over |K| ≤ r plus the tail bound (Z23), over the list of G below g_0 that
are not forced zeros, and U(0)/g_0 for the rest, as in (Z24). So it is the upper bound a checker would use, in floats. The plain tail estimate of the old code is
reported next to it. Since c_w is needed before the grid is known, the orbits of 22 × 22 × 13 are used first and those of the final grid afterwards; the larger
value counts.

**Low, central, high** as before: fastest / mean / 1.5 × slowest k-point, smallest / mean / largest width of (6N), c_w × 1 / 1 / 1.02, mismatch × 1 / 1 / 10. Times
per k-point are the stored ones; the machine is shared and nothing is timed.

## What is reported, whichever way it goes
- c_w for each t, old and new; the grid, orbits, CPU h and width of the three cases after step 2 and after step 3; eta, h, rel, t of each.
- The parts of the width: 4 A_f, 2 B, alpha. They say what limits the grid.
- The smallest strip over all orbits, where it is, and whether the sample had it; the interval of mu for rel = 0 and for the chosen rel, and at which k its ends are.
- If the cost does not fall, or rises after step 4, that is the result.

All of it goes to `results-reduced.toml`; `results.toml` stays as it is. Everything is [estimate]: floats, the density of a 4-grid, nu read off the levels.

## What we expect
A_f does not depend on c_w. If it is what limits the grid, the gain is small. We expect 18 to 21 in place of 22, and 2.5 to 3.5 CPU h.

## Added 2026-12-29, while the control ran and before any other number
Writing section 6 of the note showed two things that the estimate leaves out. Both make the grid larger, so they are computed too:

5. **One mu.** `estimate.py` takes at each k0 the mu that is best there. (S) of the note has one mu for all k0, for the energy (rel = 0) and the density
   (rel > 0), at v = eta² and not only at v = 0. The three cases are repeated with this, at every orbit of the grid of step 4, starting from the grids of
   step 3 and raising m until the width fits. The mu is the one with the largest strip at rel = 0; another choice might do slightly better.
6. **The list of directions.** The estimate uses a list with vertices of length at most 1.005. The central case of step 5 is repeated with (Z16), 12 vertices
   of length 1.27, and with the 162 vertices of section 6.3, length 1.04.

Step 4 repeats the central case with those points of the whole grid that have the smallest strips (15 for rel = 0, 15 for the chosen rel) or end an interval of
mu, not with all of them: the others do not enter a minimum. It does so whether or not the smallest strip is below that of the sample. Both costs are
reported, with a free mu (comparable to the old number) and with one mu (what (S) needs). The second is the cost of the statement in the note.

## Added 2026-12-29, after step 2 and the first row of step 3
In step 2 the best of the four ratios m3/m1 was the last one, 1.2 (20 × 20 × 13, 308 orbits, against 336 for the other three). So the search over four ratios
is too narrow, and rounding m3 up along a ratio skips grids. Hence:

7. **All shapes.** For each case, every m1 × m1 × m3 with at most as many orbits as the best grid of step 3 (and at least 75 % of them, h at most 1.12 times
   as large) is tried, in the order of the orbits; the first that fits is the result of step 3. Steps 5 and 6 go on from there through all shapes in the same
   order, with h at most 1.02 times as large, in place of raising m along four ratios. The filters on h save time; a grid they leave out could only be cheaper.

Two shortcuts, both checked on the central row with the old c_w (`control_memo`: same grid and cost, width 0.5 % larger): a strip found once for the same
h, rel, t and k0 is reused by the other cases, and the bisection starts from 26 in place of 200.

## Added 2026-12-29, after step 5 and the first grid of step 6
With (Z16) the strip at 20 × 20 × 13 is 0.099 in place of 0.125, so the grid that fits is far above 308 orbits, and trying all shapes on the way would take
hours. Step 6 therefore bisects m1 along two ratios m3/m1, 1.1 and 1.22 times that of the lattice (1.22 is the best one of step 3). The cost found is one
that suffices; another shape may be somewhat cheaper. Step 5 is not touched by this: it was done over all shapes, and the first one fitted.

## Added 2026-12-29, what of step 6 was done
- **162 vertices of section 6.3, central case:** both ratios are finished. Ratio 1.1 gives 21 × 21 × 13, 336 orbits, 3.6 CPU h, width 5.8e-4 Ry. Ratio 1.22 gives 21 × 21 × 14, 384 orbits, 4.1 CPU h, width 4.0e-4 Ry. The first is the result (`one_mu-162`; the file keeps only the cheaper one). Other shapes were not tried, so a cheaper grid is possible.
- **(Z16):** only the strip at 20 × 20 × 13 is known, 0.0987 in place of 0.1250. 4A_f alone is then about 1.5e-3 Ry, so the grid does not fit. The search over larger grids was not finished, and there is no cost.
- **Not planned and not done:** low and high cases for either list, and the strip or c_w at the orbits of 21 × 21 × 13 itself (the k_0 of 20 × 20 × 13 were used).

## Added 2026-12-29: 21 × 21 × 13 itself, with the checker of `experiments/rhfnband`
The last line above is now done for the 162 vertices, with the starting values of the first version of `make.py` (mu 0.14415 Ry; energy η 0.12318; density η 0.115, rel 0.0036152, t = 1 Ry). No full run and no energy. What was chosen afterwards is in the last section.
"Measured" is the exact checker, "float" is `survey.py`, "estimated" is arithmetic on these.

**c_w (float, all 336 orbits).** c_k at t = 1 Ry, scaled units: min 0.81503, median 0.81778, max 0.82017 at Γ. The claim in the certificate is 1.40671. It holds, but 1 % above the maximum would be 0.8284.
The reason is line 106 of `make.py` in the version measured: its κ is 8π/(√0.5 A2^1.5)/u = 0.17206, the right one is 8π/(√2 A2^1.5)/u² = 0.05967. The checker has the right one, and `make.py` takes it from the crystal since commit 985410f. In Ry the maximum is 0.6830, as in `c_w-20-13` of `results-reduced.toml`.

**Strips (float, all 336 orbits, trial basis up to 120; 23 CPU min).** h r_1 + v r_2, which must be below 1:

| | min | median | max | orbits ≥ 1 |
|---|---|---|---|---|
| energy | 0.40619 | 0.88211 | 0.98401 at (5, 5, 1) | 0 |
| density | 0.40517 | 0.90051 | 1.00996 at (5, 5, 1) | 5 |

h r_1' is at most 0.069 everywhere. The basis of the certificate (up to 485) gives values about 0.6 % lower at these points: density 1.0043 at (5, 5, 1), 1.0029 at (5, 5, 2), 1.00003 at (4, 6, 1), 0.9991 at (4, 6, 2), 0.9965 at (5, 6, 2), 0.9900 at (5, 6, 1); energy 0.9788 at (5, 5, 1). So three orbits fail, not five.

**Three k-points and the two pairs (measured, shared machine, one thread each):**

| task | certificate | CPU s | MB | energy: h r_1', h r_1 + v r_2 | density: h r_1', h r_1 + v r_2 |
|---|---|---|---|---|---|
| (2, 9, 4) | `make.py` | 49.4 | 673 | 0.0366, 0.8971 | 0.0383, 0.9180 |
| (0, 3, 2), most waves up to F = 208 (17832) | `make.py` | 46.7 | 648 | 0.0452, 0.7587 | 0.0470, 0.7691 |
| (5, 5, 1), the worst strip | `make.py` | refused | | | 1.0043 |
| (5, 5, 1) | changed, below | 48.9 | 671 | 0.0635, 0.9612 | 0.0657, 0.9558 |
| pair a = 0.3 | changed | 66.1 | 840 | | |
| pair a = 0.7 | changed | 150.8 | 1453 | | |

The basis hardly varies: 17715 to 17832 waves up to 208, 301 to 324 up to 14. So a mean over three points is good enough for the time.

**Full run (estimated):** 336 × 48.3 s + 217 s = 4.6 CPU h, in place of 3.6. With 2 jobs 2.3 h on free cores; the survey took 2.7 times its CPU time divided by 2, which would make it 6 to 7 h.

**Width (estimated: exact A_f and B, floats for the rest; alpha = 0.0115 √Ry from the table, no mismatch of the density).** The box of (Z17) may use either pair, and that version of `make.py` takes a = 0.7. The estimate had taken the better one, a = 0.3: with it 4A_f = 7.22e-5 Ry, the stored number.

| pair of the box | c_w | density η | 4A_f (Ry) | 2B (√Ry) | (alpha + 2B)²/2 (Ry) |
|---|---|---|---|---|---|
| a = 0.7 | 1.4067 | 0.115 | 2.5e-4 | 0.1005 | 6.3e-3 |
| a = 0.7 | 0.8284 | 0.115 | 2.5e-4 | 0.0592 | 2.5e-3 |
| a = 0.3 | 1.4067 | 0.115 | 7.2e-5 | 0.0287 | 8.1e-4 |
| a = 0.3 | 0.8284 | 0.115 | 7.2e-5 | 0.0169 | 4.0e-4 |
| a = 0.3 | 0.8284 | 0.112 | 7.2e-5 | 0.0233 | 6.0e-4 |
| a = 0.3 | 0.8284 | 0.110 | 7.2e-5 | 0.0288 | 8.1e-4 |

**What we suggested then, and did not choose.** The density strip fails and the energy strip has a margin of 0.021 only. At (5, 5, 1), full basis, floats: density η 0.113 gives 0.972, 0.111 gives 0.940; energy η 0.121 gives 0.947; half of rel gives 0.929 but about doubles B; mu = 0.10 or 0.18 Ry makes both worse.
So: density η 0.112, energy η 0.122, the box with a = 0.3 for both, c_w claimed at 0.8284. This is the changed certificate in the table of times (a scratch file, not in the repository). Its width would be about 7e-4 Ry per cell (4A_f at this η is about 8e-5). Its strips were computed at (5, 5, 1), (5, 5, 2) and (4, 6, 1) only (at most 0.9612), not at all orbits.

## Added 2026-12-29: what was chosen for 21 × 21 × 13
Both η stay (energy 0.12318, density 0.115). The rel of the density is 0.0030 in place of 0.0036152, and the pair a = 0.3 is used three times: energy box, density box, trial. The claim is c_w = 0.82837, 1 % above the largest c_k.
Everything below is a float estimate. No full run of the checker was done on this certificate, and no energy is claimed.

**Width (float estimate, printed by `make.py` from the certificate it wrote).** ubar − l per k-point is an input: the mean, 1.933e-7 Ry, and the largest, 2.089e-7 Ry, of the three values `width_6N` in `rhfhcp/results.toml`, measured on another grid. |rho~ − rho| and tau are left out; both make the width larger.

| pair, three times | ubar − l | 4A_f (mRy) | 2B (√Ry) | alpha (√Ry) | width (mRy) |
|---|---|---|---|---|---|
| a = 0.3, chosen | mean | 0.0722 | 0.02027 | 0.01159 | 0.580 |
| a = 0.3, chosen | largest | 0.0722 | 0.02027 | 0.01205 | 0.595 |
| a = 0.7 | mean | 0.2513 | 0.07125 | 0.01962 | 4.380 |
| a = 0.7 | largest | 0.2513 | 0.07125 | 0.02039 | 4.451 |

**Strips (float estimate, `survey.py`).** h r_1 + v r_2, which must be below 1. All 336 orbits with the trial basis up to 120 (1424 CPU s), then the ten with the largest strips with the basis of the certificate, up to 485 (140 CPU s):

| | min | median | max | orbits ≥ 1 | max of the ten, basis up to 485 |
|---|---|---|---|---|---|
| energy | 0.40619 | 0.88211 | 0.98401 at (5, 5, 1) | 0 | 0.97880 at (5, 5, 1) |
| density | 0.39651 | 0.87681 | 0.98343 at (5, 5, 2) | 0 | 0.97810 at (5, 5, 2) |

The ten are (5, 5, 1), (5, 5, 2), (4, 6, 2), (4, 6, 1), (5, 6, 2), (5, 6, 3), (3, 7, 2), (5, 6, 1), (4, 5, 1), (3, 7, 1). h r_1' is at most 0.069. c_k (float estimate): at most 0.82017, at Γ; among the ten at most 0.81720, at (3, 7, 1).
