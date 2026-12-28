# Plan: block bounds at one k-point, helium in the simple cubic cell

Written before the checker of this directory was run on anything. Formula numbers are those of notes/rhf-local-psp.md; the block forms
are in notes/rhf-block-kpoint.md. Units: K in 2π/a, energies in Ry unless divided by u = (2π/a)² ≈ 0.7209 Ry.

## Operator and k-points

The operator of notes/rhf-local-psp.md: a = 7.4 bohr, `rho.json`, |G|² ≤ 1248. In the simple cubic (sc) cell with the same a there are
4 atoms and N = 4 occupied bands. W is the same function; its coefficients at integer triples outside the fcc reciprocal lattice are 0.

Folding: the fcc reciprocal lattice Λ* (triples all even or all odd) has index 4 in Z³, with cosets 0, (1,0,0), (0,1,0), (0,0,1). So the
levels at k in the sc cell are the fcc levels at k + {0, (1,0,0), (0,1,0), (0,0,1)}. For k = j/40 with j of one parity the four points
are again on the 40³ grid, because 40 is even. The driver checks that the four fcc wave lists tile the sc list exactly.

| k = j/40 | fcc points |
|---|---|
| (0, 0, 0) | Γ and three X points (three equal levels at the top) |
| (13, 7, 3) | general |
| (20, 20, 20) | four L points: four equal levels, and the smallest distance from nu to the next level (0.6354 against 0.625) |

## Parameters

- pairs (a, b) of (3)': (0.35, 1.48), (0.65, 5.0), proven for this W in the fcc cell; nu = 0.625, U = −0.082 (mu = 0.2715, g = 0.3535);
  c = 3; E = 42, F = 416 (bounds on |K|², in units of u); trial vectors on |K|² ≤ 832. All are the values of the fcc run.
- sigma and the pair in (6): the pair and the i/64 with the smallest float value of the sum. Not trusted, any choice is valid.
- s in (6): float value of the largest Ritz value plus 2^-30, rounded; then proven to be large enough.
- Trial vectors: float eigenvectors at the four fcc points, put at their places in the sc list, multiplied from the right by
  Q = [[1,−2,−3,−4],[2,1,−4,3],[3,4,1,−2],[4,−3,2,1]]/√30, then rounded to multiples of 2^-30. The checker is not told about the splitting.

If the count is refused at (20,20,20) because the remainder lambda has grown (its bound is a Frobenius norm over 4 times as many rows),
that is a result to report. Then one repetition with F = 624 is allowed at that point, and is reported as such.

## Reference

The frozen `rhfpsp/kpoint.py` at the four fcc points with the same parameters. [L, U_ref] = sums of the four l and of the four Rayleigh
quotients. The two calculations share the float eigenvectors, the potential and some functions, so their upper ends agree almost by
construction. The independent parts are the wave lists, the matrices, the count, the residual and the lower bound.

## What counts as passing, at each k

1. The count is proven: exactly 4 levels below mu, none in (−0.082, 0.625).
2. The enclosure [l, ubar] of the sum of the four levels overlaps [L, U_ref].
3. Its width is at most 1.5 times the sum of the four single-band widths. Expected: 1.0 at (20,20,20) and between 1.0 and 1.4 at
   the others, since s replaces each band's own Rayleigh quotient in A_K, and one sigma serves all bands. In Ry, 1.5e-6 to 2.5e-6.
4. Expected cost, not a criterion: n ≈ 1150, n + q ≈ 35 500, one to three CPU minutes per k-point.

## Controls, at k = 0; each of 1 to 5 must be refused

1. N = 3: the vectors of Γ and two X points, mixed by a 3×3 rotation. The third X level is below nu. Expected: matrix not positive.
2. nu = (float value of the fifth level) + 0.002 Ry. Expected: matrix not positive.
3. The fourth column replaced by a copy of the first. Expected: Gram matrix not positive definite.
4. The fourth column replaced by the first plus noise of relative size 1e-6. Expected: the largest Ritz value is above U.
5. The fourth column replaced by the first plus 1e-6 times the fourth. The span is the right one up to rounding, so the statement asked
   for is TRUE, but c'XX* hardly lifts the fourth level. Expected: refused for lack of positivity (or already for the Ritz value,
   because of the rounding).
6. rho at the orbit (1,1,1) increased by 1e-5. The enclosure for this operator must be proven and must MISS the reference. Expected shift of the sum about
   +2e-5. The operator changes by at most 8 · kappa · 1e-5/3 < 1e-5 Ry in norm, so (3)' holds for it with b + 1e-4, and those b are used.
7. The same with 1e-6 instead of 1e-5: expected shift about 2e-6, near the widths. No criterion; it shows where the comparison stops seeing.
