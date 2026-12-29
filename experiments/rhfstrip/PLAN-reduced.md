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
