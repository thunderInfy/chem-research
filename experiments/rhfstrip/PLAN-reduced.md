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
